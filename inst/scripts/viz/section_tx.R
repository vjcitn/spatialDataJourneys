## Precompute, once, each transcript's role in RCTD's call over the whole
## section, for section_view.py.
##
##     SDJ_SRC=... Rscript section_tx.R outdir                     # xenpanc
##     SDJ_SRC=... Rscript section_tx.R outdir result.rds store   # any section
##
## result.rds is the rctdSplitTiled() result; store, the SpatialData store
## it was fitted to (only its points/transcripts are read).
##
## Writes, under outdir:
##   tx/band=<k>/part-<i>.parquet  one row per transcript (codewords dropped),
##       hive-partitioned in 250 µm bands of y and sorted by x within each
##       file, so a viewport query reads only a few row groups. Columns:
##       x, y, z, gene, cell_id, qv, nuc, role, pa, pb.
##       role: 0 used, 1 dropped by DE filter, 2 gene not in reference,
##             3 cell not fitted, 4 no cell, 5 below qv 20 (first that applies,
##             in the order of .tx_explain() in txwindow.R, read backwards).
##       pa, pb: for used transcripts, the gene's profile value (renorm,
##             fraction of counts) for the cell's RCTD first and second type
##             in the cell's tile; NaN otherwise.
##   top3.parquet   tile, gene, top: the three highest profiles, as in the hovers
##   meta.json      band width, roles, per-tile kept-gene counts, panel size
##
## The cell-level fields of the hover (call, class, types, pair weights)
## are read by the viewer from the table written by writeTable().
## Deterministic: no sampling.

suppressMessages({
    src <- Sys.getenv("SDJ_SRC")
    if (nzchar(src)) pkgload::load_all(src, quiet = TRUE) else library(spatialDataJourneys)
    library(SingleCellExperiment); library(arrow); library(dplyr)
})
options(error = NULL)
args <- commandArgs(TRUE)
if (!length(args) %in% c(1, 3))
    stop("usage: Rscript section_tx.R outdir [result.rds store]")
out <- args[1]
if (dir.exists(file.path(out, "tx"))) stop(out, "/tx exists; remove it first")
dir.create(file.path(out, "tx"), recursive = TRUE, showWarnings = FALSE)

BAND <- 250
ROLES <- c("used", "dropped by DE filter", "gene not in reference",
           "cell not fitted", "no cell", "below qv 20")

t0 <- Sys.time()
res <- readRDS(if (length(args) == 3) args[2] else xenpancResult())
rt <- metadata(res)$rctd_tiles
prof <- lapply(rt, function(t) as.matrix(t$cell_type_info$renorm[[1]]))
reg <- lapply(rt, `[[`, "gene_list_reg")
genes <- rownames(res)
tiles <- names(rt)
## kept[gene, tile]: gene survived the tile's DE filter
kept <- vapply(reg, function(r) genes %in% r, logical(length(genes)))
rownames(kept) <- genes

## top three profiles per tile and gene, as the hovers print them
.per100 <- function(p) ifelse(p >= 0.01, sprintf("%.2f", 100 * p), sprintf("%.3f", 100 * p))
top3 <- do.call(rbind, lapply(tiles, function(t) {
    P <- prof[[t]]
    data.frame(tile = t, gene = rownames(P), top = apply(P, 1, function(p) {
        s <- sort(p, decreasing = TRUE)[1:3]
        paste(sprintf("%s %s", names(s), .per100(s)), collapse = " · ")
    }))
}))
write_parquet(top3, file.path(out, "top3.parquet"))

cid <- colnames(res)
store <- if (length(args) == 3) args[3] else xenpancStore()
ds <- open_dataset(file.path(store, "points/transcripts/points.parquet"))
counts <- integer(length(ROLES)); names(counts) <- ROLES
for (f in seq_along(ds$files)) {
    tx <- open_dataset(ds$files[f]) |>
        select(x, y, z, feature_name, cell_id, overlaps_nucleus, qv) |>
        collect()
    g <- as.character(tx$feature_name)
    keep <- !grepl("Codeword|^BLANK_", g)   # BLANK_: Xenium 1.x unused codewords
    tx <- tx[keep, ]; g <- g[keep]
    tx$cell_id <- as.character(tx$cell_id)  # integer before Xenium 1.3
    k <- match(tx$cell_id, cid)
    tile <- res$tile[k]
    gi <- match(g, genes)
    ti <- match(tile, tiles)
    inreg <- !is.na(gi) & !is.na(ti)
    inreg[inreg] <- kept[cbind(gi[inreg], ti[inreg])]
    role <- ifelse(tx$qv < 20, 5L,
            ifelse(tx$cell_id %in% c("UNASSIGNED", "-1"), 4L,
            ifelse(is.na(k), 3L,
            ifelse(is.na(gi), 2L,
            ifelse(!inreg, 1L, 0L)))))
    pa <- pb <- rep(NaN, length(g))
    a <- res$first_type[k]; b <- res$second_type[k]
    for (t in unique(tile[role == 0L])) {
        j <- which(role == 0L & tile == t)
        P <- prof[[t]]
        pa[j] <- P[cbind(g[j], a[j])]; pb[j] <- P[cbind(g[j], b[j])]
    }
    d <- data.frame(x = tx$x, y = tx$y, z = tx$z, gene = factor(g), cell_id = tx$cell_id,
                    qv = tx$qv, nuc = tx$overlaps_nucleus == 1, role = role,
                    pa = pa, pb = pb, band = as.integer(floor(tx$y / BAND)))
    d <- d[order(d$band, d$x), ]
    tb <- arrow_table(d, schema = schema(
        x = float32(), y = float32(), z = float32(), gene = dictionary(int16(), utf8()),
        cell_id = utf8(), qv = float32(), nuc = boolean(), role = int8(),
        pa = float32(), pb = float32(), band = int32()))
    write_dataset(tb, file.path(out, "tx"), partitioning = "band",
                  basename_template = sprintf("part-%d-{i}.parquet", f),
                  max_rows_per_group = 50000L, existing_data_behavior = "overwrite")
    counts <- counts + tabulate(role + 1L, length(ROLES))
    message(sprintf("file %d of %d: %d transcripts, %.0f s", f, length(ds$files),
                    nrow(d), as.numeric(Sys.time() - t0, units = "secs")))
}
jsonlite::write_json(list(band = BAND, roles = ROLES, n_genes = length(genes),
                          n_kept = as.list(colSums(kept)), counts = as.list(counts)),
                     file.path(out, "meta.json"), auto_unbox = TRUE, pretty = TRUE)
print(counts)
message(sprintf("done in %.0f s", as.numeric(Sys.time() - t0, units = "secs")))
