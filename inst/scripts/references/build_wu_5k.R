## Wu et al. 2021 breast cancer atlas as RCTD references for the Xenium Prime
## 5K breast section (XZBREAST5K), restricted to that section's panel.
##
##   WU_DIR=<dir with count_matrix_*.tsv/.mtx and metadata.csv> \
##   XZBREAST5K=<path to XZBREAST5K.zarr> \
##   Rscript build_wu_5k.R
##
## Reads both inputs in place. Writes, in the working directory:
##   ref_wu_5k.rds         celltype_major (9 types)
##   ref_wu_minor_5k.rds   celltype_minor (29 types), same cells and counts
##   wu_5k_renames.csv     Wu symbol -> panel symbol, and why each panel gene
##                         is or is not in the reference
##
## Wu's matrix uses older gene symbols than the panel. A Wu symbol is renamed
## to a panel symbol only when, in org.Hs.eg.db, the panel gene (by its
## Ensembl ID or symbol) and the Wu symbol (as an alias) resolve to the same
## Entrez gene, the Wu symbol cannot name another gene in Wu's matrix (see
## the rule below), and the pairing is one-to-one. Nothing is stochastic here.
need <- function(v) { p <- Sys.getenv(v); if (!nzchar(p)) stop(v, " is not set"); p }
wd <- need("WU_DIR"); store <- need("XZBREAST5K")
suppressMessages({
    library(spatialDataJourneys); library(spatialdataR)
    library(SummarizedExperiment); library(Matrix); library(org.Hs.eg.db)
})
sel <- function(keys, cols, keytype)
    suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys, cols, keytype))

## ---- panel -------------------------------------------------------------
x <- table(readSpatialData(store, images = FALSE, labels = FALSE,
                           shapes = FALSE, points = FALSE))
panel <- rownames(x)
ens <- setNames(rowData(x)$gene_ids, panel)
cat("panel:", length(panel), "genes\n")

## ---- Wu counts ---------------------------------------------------------
w <- as(readMM(file.path(wd, "count_matrix_sparse.mtx")), "dgCMatrix")
rownames(w) <- readLines(file.path(wd, "count_matrix_genes.tsv"))
colnames(w) <- readLines(file.path(wd, "count_matrix_barcodes.tsv"))
md <- read.csv(file.path(wd, "metadata.csv"), row.names = 1)
stopifnot(identical(rownames(md), colnames(w)), !anyDuplicated(rownames(w)))
cat("Wu:", nrow(w), "genes x", ncol(w), "cells\n")

## ---- reconcile symbols -------------------------------------------------
miss <- setdiff(panel, rownames(w))
pe <- rbind(setNames(sel(ens[miss], "ENTREZID", "ENSEMBL"), c("key", "eg")),
            setNames(sel(miss, "ENTREZID", "SYMBOL"), c("key", "eg")))
pe$sym <- ifelse(pe$key %in% miss, pe$key, miss[match(pe$key, ens[miss])])
pe <- unique(pe[!is.na(pe$eg), c("sym", "eg")])

cand <- setdiff(rownames(w), panel)
wa <- sel(cand, "ENTREZID", "ALIAS"); wa <- wa[!is.na(wa$ENTREZID), ]
## Wu names each gene by one symbol. A Wu symbol S may stand for gene E only
## if (a) S is not the current symbol of a gene other than E, and (b) every
## other gene S is an alias of is already a Wu row under its own current
## symbol, so the row named S cannot be that gene.
cs <- sel(unique(wa$ENTREZID), "SYMBOL", "ENTREZID")
cs <- setNames(cs$SYMBOL, cs$ENTREZID)
ok_pair <- function(s, e) {
    others <- setdiff(unique(wa$ENTREZID[wa$ALIAS == s]), e)
    !(s %in% cs[others]) && all(cs[others] %in% rownames(w))
}
wa <- wa[mapply(ok_pair, wa$ALIAS, wa$ENTREZID), ]

j <- unique(merge(pe, wa, by.x = "eg", by.y = "ENTREZID")[, c("sym", "ALIAS")])
one <- j[table(j$sym)[j$sym] == 1 & table(j$ALIAS)[j$ALIAS] == 1, ]
amb <- setdiff(j$sym, one$sym)
if (length(amb)) cat("ambiguous, left out:", paste(amb, collapse = " "), "\n")
rownames(w)[match(one$ALIAS, rownames(w))] <- one$sym
stopifnot(!anyDuplicated(rownames(w)))

genes <- intersect(panel, rownames(w))
status <- ifelse(panel %in% one$sym, "renamed",
          ifelse(panel %in% genes, "same symbol",
          ifelse(panel %in% amb, "ambiguous rename", "absent from Wu")))
write.csv(data.frame(panel_symbol = panel, ensembl = ens,
                     wu_symbol = ifelse(status == "renamed",
                         one$ALIAS[match(panel, one$sym)],
                         ifelse(status == "same symbol", panel, NA)),
                     status = status),
          "wu_5k_renames.csv", row.names = FALSE)
print(table(status))

## ---- references --------------------------------------------------------
src <- "GEO GSE176078 (Wu et al. 2021 Nat Genet, 26 tumours, 3' Chromium)"
der <- sprintf("restricted to the %d of %d XZBREAST5K panel genes present in Wu",
               length(genes), length(panel))
nts <- c(sprintf("%d Wu symbols renamed to the panel's via org.Hs.eg.db %s (Entrez match, one-to-one): %s",
                 nrow(one), packageVersion("org.Hs.eg.db"),
                 paste(one$ALIAS, one$sym, sep = "->", collapse = ",")),
         sprintf("%d panel genes absent: %s", sum(!(panel %in% genes)),
                 paste(panel[!(panel %in% genes)], collapse = ",")))
wp <- w[genes, ]
ref <- cellTypeReference(wp, md$celltype_major, source = src,
    labelCol = "celltype_major", derivation = der, notes = nts)
saveRDS(ref, "ref_wu_5k.rds")
refm <- cellTypeReference(wp, md$celltype_minor, source = src,
    labelCol = "celltype_minor", derivation = der, notes = nts)
saveRDS(refm, "ref_wu_minor_5k.rds")

## ---- checks against the panel ------------------------------------------
dep <- Matrix::colSums(wp)
cat("\nper-cell totals over the panel genes: median", median(dep),
    " (whole transcriptome:", median(Matrix::colSums(w)), ")\n")
for (r in list(major = ref, minor = refm)) {
    cat("\n====", metadata(r)$labelCol, "\n")
    validateReference(r, panel, rctdParams(ref_UMI_min = 25), error = FALSE)
}
writeLines(capture.output(sessionInfo()), "session_build_wu_5k.txt")
