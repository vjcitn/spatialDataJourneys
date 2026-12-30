## ---------------------------------------------------------------------
## punkst: reference-free factor analysis of the transcripts, as a thin
## layer (inst/ADRs/punkst-thin-layer.md). The punkst binary is called
## with system2(); transcripts are exported with arrow. No Python.
## Stages: pts2tiles -> tiles2hex -> topic-model -> pixel-decode
## (--single-molecule) -> tile-op --annotate-cell, each cached under a
## key chained from the one before.
## ---------------------------------------------------------------------

#' Parameters for a punkst run
#'
#' Settings for \code{\link{punkstFit}}: the hexagon grid on which the
#' topic model is trained, the model, the single-molecule decode and the
#' aggregation per cell. Lengths are in microns, the unit of Xenium's
#' intrinsic coordinates.
#'
#' @section Randomness:
#' There is no seed argument. punkst takes one integer \code{--seed},
#' which \code{punkstFit()} draws from R's random number stream with
#' \code{sample.int(1e9, 1L)} and passes to the hexagon shuffle
#' (\code{tiles2hex --randomize}), the training and the decode. A call
#' preceded by \code{set.seed()} is therefore reproducible, and an
#' unseeded call is not. The seed drawn is recorded in the journey and in
#' \code{metadata(x)$punkst}. The range keeps it positive (punkst replaces
#' a seed of 0 or less with an unrecorded \code{std::random_device} draw)
#' and clear of 32-bit overflow (\code{topic-model} reseeds each epoch
#' with \code{seed + epoch}).
#'
#' A seed alone does not make a multithreaded stage reproducible, so the
#' model is trained with \code{--reproducible-init}, which seeds each
#' hexagon's initialisation separately. Checked on a 10,000-cell crop of
#' HER2+ Rep1 with one seed, each stage's files hashed: the export,
#' tiling, hexagons and model (including the per-hexagon mixtures of
#' \code{--transform}) were byte-identical at 1, 2 and 4 threads and on
#' rerun. Without the flag, two 4-thread trainings with one seed gave
#' different models. The decode and aggregation of one model were
#' byte-identical on rerun at a given thread count, and agree across
#' thread counts to within floating-point summation order (per-cell
#' probabilities within 1e-6), so a run reproduces exactly at the same
#' \code{threads}.
#'
#' @param hex_grid_dist centre-to-centre distance of the hexagon grid used
#'   to train the model, and of the decode's anchors (\code{--hex-grid-dist}).
#' @param n_topics number of factors, \code{K}.
#' @param n_epochs training passes over the hexagons.
#' @param tile_size side of the square tiles punkst processes data in.
#' @param min_count_per_feature genes with fewer transcripts in all are
#'   left out of the model.
#' @param min_count_train hexagons with fewer transcripts are not used to
#'   train.
#' @param n_moves anchors are \code{hex_grid_dist / n_moves} apart.
#' @param min_init_count minimum transcripts supporting an anchor.
#' @param top_k factors kept per molecule by the decode.
#' @param max_cell_diameter used by \code{tile-op --annotate-cell} at tile
#'   edges, and as the margin around the section's cells within which
#'   transcripts are exported.
#' @param min_qv transcripts with \code{qv} below this are not exported.
#' @param threads threads for every stage; see Randomness.
#' @return An \code{sdjParams} list.
#' @examples
#' punkstParams()
#' punkstParams(n_topics = 3L, hex_grid_dist = 18)
#' @export
punkstParams <- function(hex_grid_dist = 12, n_topics = 12L, n_epochs = 2L,
                         tile_size = 500, min_count_per_feature = 20L,
                         min_count_train = 20L, n_moves = 2L,
                         min_init_count = 20L, top_k = 3L,
                         max_cell_diameter = 50, min_qv = 20,
                         threads = 2L) {
    pos <- c(hex_grid_dist = hex_grid_dist, tile_size = tile_size,
             max_cell_diameter = max_cell_diameter)
    for (k in names(pos)) .optNum(pos[[k]], k, 0)
    for (k in names(pos)) if (is.null(pos[[k]]) || pos[[k]] <= 0)
        stop("'", k, "' must be positive", call. = FALSE)
    ints <- list(n_topics = n_topics, n_epochs = n_epochs,
                 min_count_per_feature = min_count_per_feature,
                 min_count_train = min_count_train, n_moves = n_moves,
                 min_init_count = min_init_count, top_k = top_k,
                 threads = threads)
    lo <- c(n_topics = 2, n_epochs = 1, min_count_per_feature = 0,
            min_count_train = 0, n_moves = 1, min_init_count = 0,
            top_k = 1, threads = 1)
    for (k in names(ints)) {
        v <- ints[[k]]
        if (!is.numeric(v) || length(v) != 1L || !is.finite(v) ||
            v != round(v) || v < lo[[k]])
            stop("'", k, "' must be one whole number >= ", lo[[k]],
                 call. = FALSE)
        ints[[k]] <- as.integer(v)
    }
    .optNum(min_qv, "min_qv", 0)
    if (ints$top_k > ints$n_topics) ints$top_k <- ints$n_topics
    v <- c(list(hex_grid_dist = hex_grid_dist), ints["n_topics"],
           ints["n_epochs"], list(tile_size = tile_size),
           ints[c("min_count_per_feature", "min_count_train", "n_moves",
                  "min_init_count", "top_k")],
           list(max_cell_diameter = max_cell_diameter, min_qv = min_qv),
           ints["threads"])
    d <- formals_defaults(punkstParams)
    for (k in names(ints)) d[[k]] <- as.integer(d[[k]])
    .mkParams(v, d, "sdjPunkstParams")
}

## The punkst binary: env var PUNKST, else `punkst` on PATH. Never a path
## in the code.
.needPunkst <- function() {
    b <- Sys.getenv("PUNKST", "")
    src <- "the environment variable PUNKST"
    if (!nzchar(b)) {
        b <- unname(Sys.which("punkst"))
        src <- "PATH"
    }
    if (!nzchar(b))
        stop("the punkst binary was not found. Set the environment ",
             "variable PUNKST to its path, or put 'punkst' on PATH. ",
             "Build it from https://github.com/Yichen-Si/punkst ",
             "(see inst/ADRs/punkst-thin-layer.md).", call. = FALSE)
    b <- path.expand(b)
    if (!file.exists(b) || dir.exists(b) || file.access(b, 1L) != 0L)
        stop(src, " gives '", b, "', which is not an executable file",
             call. = FALSE)
    b
}

## TRUE when punkst can be found; for examples and tests.
.havePunkst <- function()
    !inherits(try(.needPunkst(), silent = TRUE), "try-error")

## Run one punkst command, output to `log`; on failure, stop with the
## end of the log.
.punkstCall <- function(bin, args, log) {
    status <- suppressWarnings(system2(bin, shQuote(as.character(args)),
                                       stdout = log, stderr = log))
    if (!identical(as.integer(status), 0L)) {
        tl <- if (file.exists(log)) utils::tail(readLines(log, warn = FALSE), 12L)
        stop("punkst ", args[1], " failed (exit status ", status, "). ",
             "End of ", log, ":\n", paste(tl, collapse = "\n"), call. = FALSE)
    }
    invisible(log)
}

## The transcripts of a store: <store>/points/<key>/points.parquet, or a
## Parquet file or directory given directly.
.transcriptsPath <- function(store, points_key = "transcripts") {
    if (!is.character(store) || length(store) != 1L || !file.exists(store))
        stop("'store' must be the path of a SpatialData store or of a ",
             "Parquet transcript table", call. = FALSE)
    p <- file.path(store, "points", points_key, "points.parquet")
    if (file.exists(p)) return(p)
    if (grepl("\\.parquet$", store)) return(store)
    stop("no points/", points_key, "/points.parquet in '", store, "'",
         call. = FALSE)
}

## Export the transcripts for punkst: tab-separated, header line, columns
## x, y, feature, count (1), cell (column index in x, 0 for unassigned or
## not in x), nucleus. Restricted to the genes of x (which excludes the
## controls, absent from a store's table), to qv >= min_qv, and to the
## bounding box of x's cells plus `margin`. Written batch by batch; rows
## are counted as written, never taken from a Parquet footer (Xenium
## 1.0.1's is wrong).
.punkstExport <- function(path, x, min_qv, margin, file, verbose) {
    .needPkg("arrow", "read the store's transcripts")
    ds <- arrow::open_dataset(path)
    have <- names(ds)
    need <- c("x", "y", "feature_name", "cell_id")
    if (length(miss <- setdiff(need, have)))
        stop("the transcript table lacks ", paste(miss, collapse = ", "),
             call. = FALSE)
    xy <- .coordsOf(x)
    rx <- range(xy[, 1L]) + c(-1, 1) * margin
    ry <- range(xy[, 2L]) + c(-1, 1) * margin
    fr <- function(k) arrow::Expression$field_ref(k)
    flt <- fr("x") >= rx[1L] & fr("x") <= rx[2L] &
        fr("y") >= ry[1L] & fr("y") <= ry[2L]
    if ("qv" %in% have && !is.null(min_qv)) flt <- flt & fr("qv") >= min_qv
    cols <- c(need, intersect("overlaps_nucleus", have))
    rdr <- arrow::Scanner$create(ds, projection = cols, filter = flt,
                                 batch_size = 1048576L)$ToRecordBatchReader()
    genes <- rownames(x)
    cells <- colnames(x)
    tmp <- paste0(file, ".part")
    os <- arrow::FileOutputStream$create(tmp)
    on.exit(try(os$close(), silent = TRUE))
    os$write(charToRaw("#x\ty\tfeature\tcount\tcell\tnucleus\n"))
    wo <- arrow::CsvWriteOptions$create(include_header = FALSE,
                                        delimiter = "\t",
                                        quoting_style = "None")
    n <- c(read = 0, offpanel = 0, written = 0, in_cells = 0)
    while (!is.null(b <- rdr$read_next_batch())) {
        d <- as.data.frame(b)
        n[["read"]] <- n[["read"]] + nrow(d)
        f <- as.character(d$feature_name)
        ok <- f %in% genes
        n[["offpanel"]] <- n[["offpanel"]] + sum(!ok)
        if (!any(ok)) next
        d <- d[ok, , drop = FALSE]
        ci <- match(as.character(d$cell_id), cells)
        ci[is.na(ci)] <- 0L
        nuc <- if ("overlaps_nucleus" %in% names(d))
            as.integer(d$overlaps_nucleus) else integer(nrow(d))
        tb <- arrow::arrow_table(x = round(as.numeric(d$x), 3),
                                 y = round(as.numeric(d$y), 3),
                                 feature = f[ok], count = rep(1L, nrow(d)),
                                 cell = as.integer(ci), nucleus = nuc)
        arrow::write_csv_arrow(tb, os, write_options = wo)
        n[["written"]] <- n[["written"]] + nrow(d)
        n[["in_cells"]] <- n[["in_cells"]] + sum(ci > 0L)
        .say(verbose, "exported %s transcripts", format(n[["written"]],
                                                         big.mark = ","))
    }
    os$close()
    on.exit()
    if (!n[["written"]])
        stop("no transcripts left to export: check that the store matches ",
             "x (genes, cell coordinates) and min_qv", call. = FALSE)
    file.rename(tmp, file)
    n
}

## One cached stage: `dir` is complete when it holds "done". `run` is
## called with an empty `dir` and a temporary directory inside it.
.punkstStage <- function(dir, resume, run, what, verbose) {
    done <- file.path(dir, "done")
    if (resume && file.exists(done)) {
        .say(verbose, "%s: cached (%s)", what, basename(dir))
        return(invisible(dir))
    }
    unlink(dir, recursive = TRUE)
    dir.create(dir, recursive = TRUE)
    tmp <- file.path(dir, "tmp")
    .say(verbose, "%s ...", what)
    run(dir, tmp)
    unlink(tmp, recursive = TRUE)
    file.create(done)
    invisible(dir)
}

## Per-cell mixtures from tile-op --annotate-cell: one row per cell (rows
## "ALL" when components were requested), top-k
## factor/probability pairs, normalised to sum to 1. Cell 0 (unassigned)
## is dropped. Returns cells x K with integer cell indices as row names.
.punkstReadCells <- function(file, K) {
    d <- utils::read.delim(file, check.names = FALSE,
                           stringsAsFactors = FALSE)
    names(d)[1L] <- "CellID"
    ## CellComp is present only when components were requested (--icol-s)
    if ("CellComp" %in% names(d)) d <- d[d$CellComp == "ALL", , drop = FALSE]
    d <- d[d$CellID > 0L, , drop = FALSE]
    kc <- grep("^K[0-9]+$", names(d), value = TRUE)
    P <- matrix(0, nrow(d), K)
    for (k in kc) {
        f <- d[[k]]
        p <- d[[sub("^K", "P", k)]]
        ok <- !is.na(f) & f >= 0L & f < K
        P[cbind(which(ok), f[ok] + 1L)] <- p[ok]
    }
    s <- rowSums(P)
    s[s == 0] <- 1
    P <- P / s
    list(cell = d$CellID, n = d$nQuery, P = P)
}

#' Reference-free factors per cell with punkst
#'
#' Runs punkst on a section's transcripts and adds, for each cell, its
#' mixture over \code{K} expression factors. punkst learns the factors
#' without a reference or a segmentation, by LDA on a hexagonal grid of
#' transcripts; decodes every transcript against the factors present
#' around it; then sums the transcripts' probabilities per cell. The
#' result can be set beside the calls of \code{\link{rctdSplitTiled}}.
#'
#' The stages are punkst's \code{pts2tiles}, \code{tiles2hex},
#' \code{topic-model}, \code{pixel-decode --single-molecule} and
#' \code{tile-op --annotate-cell}, run with \code{system2()} on the binary
#' named by the environment variable \code{PUNKST} (else \code{punkst} on
#' the \code{PATH}). Unassigned transcripts, and those of cells not in
#' \code{x}, enter the model and the decode, and are left out only when
#' summing per cell. Transcripts are exported from the store with
#' \pkg{arrow}: genes of \code{x} only (a store's table holds no control
#' features), \code{qv >= min_qv}, within \code{max_cell_diameter} of the
#' bounding box of \code{x}'s cells, so a cropped section is fitted on its
#' own region.
#'
#' Each stage is cached in a subdirectory of \code{cache$dir} named by a
#' digest of its inputs, so changing \code{n_topics} reruns the model, the
#' decode and the aggregation but not the export, tiles or hexagons. The
#' layout of the cache is internal.
#'
#' @param x the section: \code{table()} of the SpatialData object read
#'   from \code{store}, as passed to \code{\link{rctdSplitTiled}}, or a
#'   subset of it. Four things are used:
#'   \describe{
#'     \item{\code{colnames(x)}}{must be the store's \code{cell_id}s. Each
#'       transcript's \code{cell_id} is matched to them; unmatched
#'       transcripts (unassigned, or of cells not in \code{x}) enter the
#'       model and the decode but are summed into no cell.}
#'     \item{\code{rownames(x)}}{only transcripts of these genes are
#'       exported, so punkst and RCTD see the same panel; this also drops
#'       the control probes, which a store's table does not hold.}
#'     \item{\code{reducedDim(x, "spatial")}}{cell centroids in microns,
#'       used only to bound the region exported (their bounding box widened
#'       by \code{max_cell_diameter}); a column subset of \code{x} is thus
#'       fitted on its own region, without a cropped store.}
#'     \item{the object itself}{is returned, restricted to decoded cells,
#'       with columns added; existing \code{colData} (RCTD calls, say) is
#'       kept.}
#'   }
#'   The counts of \code{x} are not used: punkst works from the store's
#'   transcripts.
#' @param store path of the SpatialData store \code{x} came from, or of
#'   its Parquet transcript table.
#' @param params from \code{\link{punkstParams}}.
#' @param cache from \code{\link{tileCache}}.
#' @param prefix prefix of the added columns and the metadata entry.
#' @param points_key the store's points element.
#' @param verbose report progress.
#' @return \code{x}, restricted to cells with at least one transcript
#'   decoded (the decode leaves out molecules that no anchor of at least
#'   \code{min_init_count} transcripts reaches, so cells in sparse tissue
#'   can lose a few transcripts or, when nearly empty, all; on HER2+ Rep1,
#'   0.06\% of the transcripts in cells, and 3,046 of 167,780 cells, 38 of
#'   them with 20 or more transcripts), with \code{colData} columns \code{<prefix>_prob} (a cells x
#'   \code{K} matrix column, rows summing to 1, factors named
#'   \code{F0}...), \code{<prefix>_top} (factor of largest probability),
#'   \code{<prefix>_top_prob} and \code{<prefix>_n_tx} (transcripts
#'   summed). \code{metadata(x)[[prefix]]} holds the model (genes x
#'   \code{K} pseudo-counts), the parameters, the seed, the export counts,
#'   the cache entry and the punkst commit (from the environment variable
#'   \code{PUNKST_COMMIT}, if set; the binary reports no version). One
#'   journey step records the run. Assays and \code{reducedDims} are
#'   returned in memory, realised if \code{x} held them out of memory
#'   (as a store read by devel spatialdataR does), so \code{saveRDS()}
#'   accepts the result.
#' @examples
#' toy <- system.file("extdata", "toy", "punkst_toy",
#'                    package = "spatialDataJourneys")
#' x <- readRDS(file.path(toy, "section.rds"))
#' x   # 900 simulated cells of types A, B, C in three bands, 15% off-band
#' if (spatialDataJourneys:::.havePunkst() &&
#'     requireNamespace("arrow", quietly = TRUE)) {
#'     set.seed(1)   # punkst's seed is drawn from R's stream
#'     y <- punkstFit(x, toy, punkstParams(n_topics = 3L),
#'                    cache = tileCache(file.path(tempdir(), "pk_cache")),
#'                    verbose = FALSE)
#'     print(table(truth = y$truth, punkst = y$punkst_top))
#' }
#' @export
punkstFit <- function(x, store, params = punkstParams(),
                      cache = tileCache(), prefix = "punkst",
                      points_key = "transcripts", verbose = TRUE) {
    .assertCells(x)
    if (!inherits(params, "sdjPunkstParams"))
        stop("'params' must come from punkstParams()", call. = FALSE)
    if (!is.character(prefix) || length(prefix) != 1L ||
        !grepl("^[A-Za-z][A-Za-z0-9_.]*$", prefix))
        stop("'prefix' must be one syntactic name", call. = FALSE)
    added <- paste0(prefix, c("_prob", "_top", "_top_prob", "_n_tx"))
    if (any(hit <- added %in% names(SummarizedExperiment::colData(x))))
        stop("colData(x) already has ", paste(added[hit], collapse = ", "),
             "; choose another 'prefix'", call. = FALSE)
    bin <- .needPunkst()
    path <- .transcriptsPath(store, points_key)
    p <- params
    ## punkst's seed, drawn from the caller's stream (never set here):
    ## positive, since punkst replaces seeds <= 0 with random_device, and
    ## well below 2^31 - 1, since topic-model reseeds with seed + epoch.
    seed <- sample.int(1e9L, 1L)
    K <- p$n_topics

    ## export, keyed on the transcript files and what selects from them
    pf <- if (dir.exists(path))
        list.files(path, recursive = TRUE, full.names = TRUE) else path
    xy <- .coordsOf(x)
    ekey <- .hashKey(list(files = basename(pf), size = file.size(pf),
                          genes = rownames(x), cells = colnames(x),
                          bbox = c(range(xy[, 1L]), range(xy[, 2L])),
                          min_qv = p$min_qv, margin = p$max_cell_diameter,
                          format = 1L))
    top <- file.path(cache$dir, paste0("punkst_", ekey))
    dir.create(top, recursive = TRUE, showWarnings = FALSE)
    tsv <- file.path(top, "tx.tsv")
    cnt_f <- file.path(top, "export.rds")
    if (cache$resume && file.exists(tsv) && file.exists(cnt_f)) {
        counts <- readRDS(cnt_f)
        .say(verbose, "export: cached (%s)", basename(top))
    } else {
        .say(verbose, "export: %s", path)
        counts <- .punkstExport(path, x, p$min_qv, p$max_cell_diameter,
                                tsv, verbose)
        saveRDS(counts, cnt_f)
    }

    ## stages, each keyed on its parameters and the key before it
    th <- as.character(p$threads)
    sd <- as.character(seed)
    k1 <- .hashKey(list(ekey, p$tile_size))
    d1 <- file.path(top, paste0("tiles_", k1))
    .punkstStage(d1, cache$resume, function(d, tmp) .punkstCall(bin, c(
        "pts2tiles", "--in-tsv", tsv, "--icol-x", 0, "--icol-y", 1,
        "--icol-feature", 2, "--icol-int", 3, "--tile-size", p$tile_size,
        "--temp-dir", tmp, "--threads", th,
        "--out-prefix", file.path(d, "tx")), file.path(d, "log")),
        "pts2tiles", verbose)
    tx <- file.path(d1, "tx")

    k2 <- .hashKey(list(k1, p$hex_grid_dist, seed))
    d2 <- file.path(top, paste0("hex_", k2))
    .punkstStage(d2, cache$resume, function(d, tmp) .punkstCall(bin, c(
        "tiles2hex", "--in-tsv", paste0(tx, ".tsv"),
        "--in-index", paste0(tx, ".index"),
        "--feature-dict", paste0(tx, ".features.tsv"),
        "--icol-x", 0, "--icol-y", 1, "--icol-feature", 2, "--icol-int", 3,
        "--hex-grid-dist", p$hex_grid_dist, "--out", file.path(d, "hex.txt"),
        "--randomize", "--seed", sd, "--temp-dir", tmp, "--threads", th),
        file.path(d, "log")), "tiles2hex", verbose)

    k3 <- .hashKey(list(k2, K, p$n_epochs, p$min_count_per_feature,
                        p$min_count_train, "reproducible-init", seed))
    d3 <- file.path(top, paste0("model_", k3))
    .punkstStage(d3, cache$resume, function(d, tmp) .punkstCall(bin, c(
        "topic-model", "--in-data", file.path(d2, "hex.txt"),
        "--in-meta", file.path(d2, "hex.json"),
        "--features", paste0(tx, ".features.tsv"),
        "--n-topics", K, "--n-epochs", p$n_epochs, "--sort-topics",
        "--min-count-per-feature", p$min_count_per_feature,
        "--min-count-train", p$min_count_train,
        "--out-prefix", file.path(d, "m"), "--transform",
        "--reproducible-init", "--threads", th, "--seed", sd),
        file.path(d, "log")),
        "topic-model", verbose)
    model_f <- file.path(d3, "m.model.tsv")

    k4 <- .hashKey(list(k3, p$hex_grid_dist, p$n_moves, p$min_init_count,
                        p$top_k, seed))
    d4 <- file.path(top, paste0("decode_", k4))
    .punkstStage(d4, cache$resume, function(d, tmp) .punkstCall(bin, c(
        "pixel-decode", "--model", model_f, "--single-molecule",
        "--in-tsv", paste0(tx, ".tsv"), "--in-index", paste0(tx, ".index"),
        "--icol-x", 0, "--icol-y", 1, "--icol-feature", 2, "--icol-val", 3,
        "--hex-grid-dist", p$hex_grid_dist, "--n-moves", p$n_moves,
        "--min-init-count", p$min_init_count, "--top-k", p$top_k,
        "--out-pref", file.path(d, "sgl"), "--output-binary",
        "--temp-dir", tmp, "--threads", th, "--seed", sd),
        file.path(d, "log")), "pixel-decode", verbose)

    k5 <- .hashKey(list(k4, p$max_cell_diameter, K))
    d5 <- file.path(top, paste0("cells_", k5))
    .punkstStage(d5, cache$resume, function(d, tmp) .punkstCall(bin, c(
        "tile-op", "--annotate-cell", "--in", file.path(d4, "sgl"),
        "--binary", "--annotate-pts", tx, "--icol-x", 0, "--icol-y", 1,
        "--icol-feature", 2, "--icol-c", 4, "--k-out", K,
        "--max-cell-diameter", p$max_cell_diameter,
        "--out", file.path(d, "cells"), "--threads", th),
        file.path(d, "log")), "annotate-cell", verbose)

    ## results onto the section
    model <- as.matrix(utils::read.delim(model_f, row.names = 1L,
                                         check.names = FALSE))
    fac <- paste0("F", seq_len(K) - 1L)
    colnames(model) <- fac
    rc <- .punkstReadCells(file.path(d5, "cells.tsv"), K)
    keep <- rc$cell[rc$cell <= ncol(x)]
    o <- order(keep)
    P <- rc$P[rc$cell <= ncol(x), , drop = FALSE][o, , drop = FALSE]
    nq <- rc$n[rc$cell <= ncol(x)][o]
    keep <- keep[o]
    dimnames(P) <- list(colnames(x)[keep], fac)
    ## Out-of-memory assays (a Zarr-backed "X" from devel spatialdataR)
    ## are realised, so the result survives saveRDS(); see .inMemory().
    out <- .inMemory(x[, keep])
    cd <- SummarizedExperiment::colData(out)
    cd[[added[1L]]] <- P
    tk <- max.col(P, ties.method = "first")
    cd[[added[2L]]] <- factor(fac[tk], levels = fac)
    cd[[added[3L]]] <- P[cbind(seq_len(nrow(P)), tk)]
    cd[[added[4L]]] <- as.integer(nq)
    SummarizedExperiment::colData(out) <- cd
    commit <- Sys.getenv("PUNKST_COMMIT", "")
    S4Vectors::metadata(out)[[prefix]] <- list(
        model = model, params = p, seed = seed,
        export = counts, cache = basename(top),
        stages = basename(c(d1, d2, d3, d4, d5)),
        punkst_commit = if (nzchar(commit)) commit else NA_character_)
    .step(out, "punkstFit", c(
        .fmtParams(p), sprintf("seed=%d", seed), "decode=single_molecule",
        sprintf("exported %s transcripts (%s in cells of x, %s off-panel dropped)",
                format(counts[["written"]], big.mark = ","),
                format(counts[["in_cells"]], big.mark = ","),
                format(counts[["offpanel"]], big.mark = ",")),
        sprintf("%d of %d cells decoded", length(keep), ncol(x)),
        sprintf("columns %s_*", prefix),
        sprintf("punkst commit %s", if (nzchar(commit)) commit else "unknown"),
        sprintf("cache entry %s", basename(top))))
}
