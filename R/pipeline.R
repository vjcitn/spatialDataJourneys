## ---------------------------------------------------------------------
## The pipeline: deconvolution and purification over resumable tiles.
##
## Tiling is not an optimisation, it is what makes the fit possible on a
## laptop: peak memory scales with cells per worker, so bounding tile size
## bounds memory, and caching each tile makes a multi-hour run survivable
## across interruptions.
## ---------------------------------------------------------------------

## write-then-rename, so a process killed mid-write cannot leave a
## truncated file that the resume logic reads as a finished tile
.saveAtomic <- function(obj, path) {
    tmp <- paste0(path, ".tmp")
    saveRDS(obj, tmp)
    file.rename(tmp, path)
}

.cached <- function(cache, name, expr, verbose = TRUE) {
    if (!isTRUE(cache$resume)) return(force(expr))
    f <- file.path(cache$dir, paste0(name, ".rds"))
    if (file.exists(f)) {
        .say(verbose, "cache hit: %s", name)
        return(readRDS(f))
    }
    v <- force(expr)
    .saveAtomic(v, f)
    v
}

## RCTD reports the fitted platform-effect scale on stdout or stderr
## depending on build, and never in the returned object, so the only way
## to keep it is to capture both streams around the call.
.runWithSigma <- function(rd, rctd) {
    n0 <- 64L
    box <- new.env(parent = emptyenv())
    box$n <- 0L
    box$v <- character(n0)
    collect <- function(m) {
        box$n <- box$n + 1L
        if (box$n > length(box$v)) length(box$v) <- 2L * length(box$v)
        box$v[box$n] <- conditionMessage(m)
        invokeRestart("muffleMessage")
    }
    rr <- NULL
    so <- utils::capture.output(
        rr <- withCallingHandlers(
            spacexr::runRctd(rd, rctd_mode = rctd$rctd_mode,
                             max_cores = rctd$max_cores),
            message = collect),
        type = "output")
    lines <- c(so, box$v[seq_len(box$n)])
    hit <- grep("sigma", lines, ignore.case = TRUE, value = TRUE)
    sig <- NA_real_
    if (length(hit)) {
        num <- regmatches(hit[length(hit)],
                          regexpr("[0-9]*\\.?[0-9]+", hit[length(hit)]))
        if (length(num)) sig <- as.numeric(num)
    }
    list(rr = rr, sigma = sig, log = lines)
}

#' Deconvolve and purify a section over resumable tiles
#'
#' Fits RCTD tile by tile, pools the tiles, and optionally purifies the
#' pooled result with SPLIT. Each tile is cached on completion, so a run
#' interrupted at any point resumes without recomputing finished work.
#'
#' The result is a plain \linkS4class{SpatialExperiment} following a
#' convention rather than a new class: assays \code{counts} and (when
#' purification ran) \code{purified}; \code{colData} columns \code{tile},
#' \code{spot_class}, \code{first_type}, \code{second_type},
#' \code{split_applied}, and \code{weights} as a cells-by-types matrix
#' column, which inherits subsetting for free. Per-tile diagnostics are in
#' \code{metadata(x)$tiles} and the reference's own history in
#' \code{metadata(x)$reference_journey}.
#'
#' Only fitted cells are returned; cells the fit rejected for depth are
#' absent, and their number is recorded in the journey. Where purification
#' was restricted by \code{splitParams(cell_classes=)}, cells outside those
#' classes carry their raw counts in the \code{purified} assay and
#' \code{split_applied} is \code{FALSE}, so no cell silently acquires a
#' purified profile it never received.
#'
#' @param x a \linkS4class{SpatialExperiment}, as from
#'   \code{\link{asSpatialExperiment}}.
#' @param reference a reference from \code{\link{cellTypeReference}}.
#' @param tiles a specification from \code{\link{tileGrid}} and relatives.
#' @param rctd parameters from \code{\link{rctdParams}}.
#' @param split parameters from \code{\link{splitParams}}.
#' @param cache from \code{\link{tileCache}}.
#' @param validate run \code{\link{validateReference}} first. Leave this on:
#'   it turns a failure that would otherwise surface on the first tile into
#'   one that surfaces in seconds.
#' @param verbose report progress and resident memory per tile.
#' @return A \linkS4class{SpatialExperiment}; see Details.
#' @export
rctdSplitTiled <- function(x, reference,
                           tiles = tileGrid(6L, 4L),
                           rctd = rctdParams(),
                           split = splitParams(),
                           cache = tileCache(),
                           validate = TRUE,
                           verbose = TRUE) {
    .assertSpatial(x)
    .assertReference(reference)
    .needSpacexrFork()
    if (isTRUE(split$run)) .needPkg("SPLIT", "purify the deconvolution result")

    dir.create(cache$dir, showWarnings = FALSE, recursive = TRUE)
    tdir <- file.path(cache$dir, "tiles")
    dir.create(tdir, showWarnings = FALSE, recursive = TRUE)

    cnt <- .asDgC(SummarizedExperiment::assay(x, "counts"))
    xy  <- SpatialExperiment::spatialCoords(x)[, 1:2, drop = FALSE]
    rownames(xy) <- colnames(cnt)
    depth <- Matrix::colSums(cnt)

    refm <- SummarizedExperiment::assay(reference, "counts")
    g <- intersect(rownames(refm), rownames(cnt))
    if (!length(g))
        stop("reference and experiment share no genes", call. = FALSE)
    .say(verbose, "%d shared genes; %d panel genes absent from the reference",
         length(g), length(setdiff(rownames(cnt), g)))

    if (validate) validateReference(reference, panel = rownames(cnt),
                                    rctd = rctd)

    ## Depth floors scale with the data when not supplied: a fixed default
    ## tuned for one platform's depth is wrong on another's.
    umi <- rctd$UMI_min
    if (is.null(umi)) umi <- max(10, floor(stats::quantile(depth, 0.02)))
    umis <- rctd$UMI_min_sigma
    if (is.null(umis)) umis <- max(25, floor(stats::median(depth) / 2))
    .say(verbose, "UMI_min = %d, UMI_min_sigma = %d", umi, umis)

    lab <- factor(SummarizedExperiment::colData(reference)[[.labelCol(reference)]])
    ref_se <- SummarizedExperiment::SummarizedExperiment(
        assays  = list(counts = refm[g, , drop = FALSE]),
        colData = S4Vectors::DataFrame(cell_type = lab,
                                       row.names = colnames(refm)))

    ## The tiling is cached too, so a resumed run uses the same partition
    ## the finished tiles were computed under.
    tl <- .cached(cache, "tiles", makeTiles(xy, tiles), verbose)
    .say(verbose, "%d tiles, %d-%d cells each", length(tl),
         min(lengths(tl)), max(lengths(tl)))

    nt <- length(tl)
    diag_cells <- integer(nt); diag_create <- numeric(nt)
    diag_run <- numeric(nt); diag_sigma <- numeric(nt); diag_rss <- numeric(nt)
    for (k in seq_len(nt)) {
        nm <- names(tl)[k]
        f <- file.path(tdir, paste0(nm, ".rds"))
        if (cache$resume && file.exists(f)) {
            tr <- readRDS(f)
            diag_cells[k] <- length(tl[[k]]); diag_create[k] <- tr$secs[["create"]]
            diag_run[k] <- tr$secs[["run"]]
            diag_sigma[k] <- if (is.null(tr$sigma)) NA_real_ else tr$sigma
            diag_rss[k] <- NA_real_
            .say(verbose, "skip %s (done)", nm)
            next
        }
        ix <- tl[[k]]
        t1 <- system.time(
            rd <- spacexr::createRctd(
                SpatialExperiment::SpatialExperiment(
                    assays = list(counts = cnt[g, ix, drop = FALSE]),
                    colData = S4Vectors::DataFrame(
                        row.names = colnames(cnt)[ix]),
                    spatialCoords = xy[ix, , drop = FALSE]),
                ref_se, cell_type_col = "cell_type",
                require_int = rctd$require_int,
                UMI_min = umi, UMI_min_sigma = umis,
                ref_UMI_min = rctd$ref_UMI_min,
                ref_n_cells_min = rctd$ref_n_cells_min))[["elapsed"]]
        t2 <- system.time(fit <- .runWithSigma(rd, rctd))[["elapsed"]]
        rr <- fit$rr

        keep <- intersect(c("spot_class", "first_type", "second_type"),
                          colnames(SummarizedExperiment::colData(rr)))
        .saveAtomic(list(
            cells   = colnames(rr),
            cd      = as.data.frame(
                        SummarizedExperiment::colData(rr)[, keep, drop = FALSE]),
            weights = as.matrix(SummarizedExperiment::assay(rr, "weights")),
            sigma   = fit$sigma,
            secs    = c(create = t1, run = t2)), f)

        diag_cells[k] <- length(ix); diag_create[k] <- t1; diag_run[k] <- t2
        diag_sigma[k] <- fit$sigma; diag_rss[k] <- .rss_mb()
        .say(verbose, "%s: %d cells, createRctd %.0fs, runRctd %.0fs, sigma %s",
             nm, length(ix), t1, t2,
             if (is.na(fit$sigma)) "?" else format(fit$sigma))
        rm(rd, rr, fit); gc()
    }

    tdiag <- S4Vectors::DataFrame(
        tile = names(tl), cells = diag_cells, create_s = diag_create,
        run_s = diag_run, sigma = diag_sigma, peak_rss_mb = diag_rss)

    ## Pooling. Tiles can see different cell-type subsets, so weight
    ## matrices are padded to the union before binding.
    pooled <- .cached(cache, "pooled", {
        cds <- vector("list", nt); ws <- vector("list", nt)
        for (k in seq_len(nt)) {
            tr <- readRDS(file.path(tdir, paste0(names(tl)[k], ".rds")))
            cds[[k]] <- data.frame(cell = tr$cells, tile = names(tl)[k],
                                   tr$cd, stringsAsFactors = FALSE)
            ws[[k]] <- tr$weights
            rm(tr)
        }
        types <- Reduce(union, lapply(ws, rownames))
        for (k in seq_len(nt)) {
            m <- ws[[k]]
            miss <- setdiff(types, rownames(m))
            if (length(miss))
                m <- rbind(m, matrix(0, length(miss), ncol(m),
                                     dimnames = list(miss, colnames(m))))
            ws[[k]] <- m[types, , drop = FALSE]
        }
        list(cd = do.call(rbind, cds), weights = do.call(cbind, ws))
    }, verbose)

    cd <- pooled$cd
    W <- t(pooled$weights)                                # cells x types
    cells <- cd$cell
    W <- W[cells, , drop = FALSE]
    .say(verbose, "pooled: %d of %d cells fitted (%d rejected for depth)",
         length(cells), ncol(cnt), ncol(cnt) - length(cells))

    raw <- cnt[g, cells, drop = FALSE]
    pur <- NULL
    split_applied <- rep(FALSE, length(cells))

    if (isTRUE(split$run)) {
        sp <- .cached(cache, "split", {
            sel <- if (is.null(split$cell_classes)) rep(TRUE, length(cells)) else
                cd$spot_class %in% split$cell_classes
            args <- c(list(
                counts = raw[, sel, drop = FALSE],
                deconvolution_weights = W[sel, , drop = FALSE],
                ## SPLIT requires cell types in rows and genes in columns,
                ## which is the transpose of its documented orientation;
                ## referenceMeans() names the orientation so this cannot
                ## be got wrong silently.
                reference = referenceMeans(reference, genes = g,
                                           orientation = "types_x_genes")[
                                               colnames(W), , drop = FALSE],
                primary_cell_type = stats::setNames(
                    as.character(cd$first_type[sel]), cells[sel]),
                DO_output_sce = TRUE,
                DO_remove_residual_contamination =
                    split$remove_residual_contamination),
                if (!is.null(split$belonging_threshold))
                    list(belonging_threshold = split$belonging_threshold),
                split$extra)
            list(out = do.call(SPLIT::rctd_free_purify, args), sel = sel)
        }, verbose)

        sel <- sp$sel
        pa <- grep("purif", SummarizedExperiment::assayNames(sp$out),
                   value = TRUE)
        if (!length(pa)) pa <- SummarizedExperiment::assayNames(sp$out)[1]
        pm <- SummarizedExperiment::assay(sp$out, pa[1])
        ## Cells outside the purified set keep their raw profile and are
        ## flagged, rather than carrying an NA or an implied purification.
        ## One block assignment, against a block already aligned to the
        ## full gene set: assigning per gene into a sparse matrix would
        ## rebuild its index on every write.
        idx <- match(colnames(pm), cells)
        if (anyNA(idx))
            stop("SPLIT returned cells not present in the pooled fit",
                 call. = FALSE)
        blk <- raw[, idx, drop = FALSE]
        common <- intersect(rownames(pm), g)
        blk[common, ] <- pm[common, , drop = FALSE]
        pur <- raw
        pur[, idx] <- blk
        split_applied <- logical(length(cells))
        split_applied[idx] <- TRUE
        rm(blk)
        .say(verbose, "purified %d cells; retained %.1f%% of counts",
             sum(split_applied),
             100 * sum(pur[, split_applied]) / sum(raw[, split_applied]))
        rm(sp); gc()
    }

    assays <- list(counts = raw)
    if (!is.null(pur)) assays$purified <- .asDgC(pur)

    coldat <- S4Vectors::DataFrame(
        tile = cd$tile,
        spot_class = as.character(cd$spot_class),
        first_type = as.character(cd$first_type),
        second_type = if ("second_type" %in% colnames(cd))
            as.character(cd$second_type) else NA_character_,
        split_applied = split_applied,
        row.names = cells)
    coldat$weights <- W

    out <- SpatialExperiment::SpatialExperiment(
        assays = assays, colData = coldat,
        spatialCoords = xy[cells, , drop = FALSE])

    S4Vectors::metadata(out)$tiles <- tdiag
    S4Vectors::metadata(out)$reference_journey <- journey(reference)
    S4Vectors::metadata(out)$journey <- journey(x)
    out <- .step(out, "rctdSplitTiled", c(
        sprintf("tiles=%d (%s)", nt, tiles$kind),
        sprintf("rctd: %s", .fmtParams(rctd)),
        sprintf("UMI_min=%d UMI_min_sigma=%d (derived=%s)", umi, umis,
                is.null(rctd$UMI_min)),
        sprintf("split: %s", if (isTRUE(split$run)) .fmtParams(split) else "not run"),
        sprintf("%d of %d cells fitted", length(cells), ncol(cnt)),
        sprintf("sigma range %.2f-%.2f", min(diag_sigma, na.rm = TRUE),
                max(diag_sigma, na.rm = TRUE)),
        sprintf("%d shared genes", length(g))))
    out
}
