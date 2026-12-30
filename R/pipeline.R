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

## RCTD per-cell outputs kept beyond the four the result is built on, and
## the weight assays. Each becomes a colData column prefixed "rctd_".
.rctdExtra <- c("first_class", "second_class", "conv_all", "conv_doublet",
                "min_score", "singlet_score", "weights_full",
                "weights_unconfident")
.rctdWeights <- c("weights", "weights_full", "weights_unconfident")

## RCTD state worth keeping per tile. Q_mat and X_vals are omitted: they
## are a lookup table determined by sigma, and several MB per tile.
.rctdState <- function(rr, log) {
    iv <- S4Vectors::metadata(rr)$internal_vars
    list(config = S4Vectors::metadata(rr)$config,
         proportions = iv$proportions,
         gene_list_reg = iv$gene_list_reg,
         gene_list_bulk = iv$gene_list_bulk,
         cell_type_info = S4Vectors::metadata(rr)$cell_type_info,
         log = log)
}

## Bind types x cells weight matrices from tiles that may have seen
## different cell-type subsets, padding each to the union with zeros.
.padBind <- function(ms) {
    types <- Reduce(union, lapply(ms, rownames))
    for (k in seq_along(ms)) {
        m <- ms[[k]]
        miss <- setdiff(types, rownames(m))
        if (length(miss))
            m <- rbind(m, matrix(0, length(miss), ncol(m),
                                 dimnames = list(miss, colnames(m))))
        ms[[k]] <- m[types, , drop = FALSE]
    }
    do.call(cbind, ms)
}

## SPLIT 0.3.0 (method_agnostic_purification.R:186) tests row sums for
## exact equality with 1. This is its message, matched verbatim so that
## nothing else it says is ever muffled.
.splitSumWarning <- "Some deconvolution weights do not sum to 1."

## The caller's random number state, saved with each cached tile and put
## back on resume. A NULL state means the stream was never initialised,
## and is restored as such. .rngMissing marks a tile file that predates
## saving the state.
.rngMissing <- structure(list(), class = "sdjRngMissing")
.rngGet <- function()
    get0(".Random.seed", envir = globalenv(), inherits = FALSE)
.rngPut <- function(state) {
    if (is.null(state)) {
        if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
            rm(".Random.seed", envir = globalenv())
    } else {
        assign(".Random.seed", state, envir = globalenv())
    }
    invisible(NULL)
}

## A short, stable digest of an R object, for naming cache entries by
## content. Base R only: serialise uncompressed to a file and take its MD5.
.hashKey <- function(x, n = 12L) {
    f <- tempfile(fileext = ".rds")
    on.exit(unlink(f))
    saveRDS(x, f, compress = FALSE)
    substr(unname(tools::md5sum(f)), 1L, n)
}

## Name of the cache subdirectory for one RCTD fit: a digest of the
## counts and coordinates of the section, the reference counts and labels
## (restricted to the shared genes), the tiling specification, the RCTD
## parameters and the depth floors derived from the data.
## Parameters added after cache entries existed, by the version that
## added them, oldest first. A fit keyed by an earlier version behaved as
## the later parameters' defaults do, so, newest version first, a group
## whose entries are all at their defaults is left out of the key, and
## the earlier version's key is reproduced exactly. The first group not
## at its defaults stops the stripping: no earlier key can match.
.rctdLaterParams <- list(
    "0.0.23" = list(ref_n_cells_max = 10000L, downsample = "per_tile"),
    "0.0.24" = list(confidence_threshold = NULL, doublet_threshold = NULL,
                    max_multi_types = NULL, class_df = NULL,
                    gene_cutoff = NULL, fc_cutoff = NULL,
                    gene_cutoff_reg = NULL, fc_cutoff_reg = NULL,
                    gene_obs_min = NULL, pixel_count_min = NULL,
                    UMI_max = NULL))
.rctdKeyParams <- function(rctd) {
    for (grp in rev(.rctdLaterParams)) {
        later <- intersect(names(grp), names(rctd))
        at_default <- vapply(later, function(k)
            identical(rctd[[k]], grp[[k]]), logical(1))
        if (!all(at_default)) break
        keep <- setdiff(names(rctd), later)
        d <- attr(rctd, "defaults")
        rctd <- .mkParams(unclass(rctd)[keep], d[setdiff(names(d), later)],
                          class(rctd)[1])
    }
    rctd
}

## Which rctdParams() entries go to which spacexr function, when non-NULL.
.createRctdArgs <- c("gene_cutoff", "fc_cutoff", "gene_cutoff_reg",
                     "fc_cutoff_reg", "gene_obs_min", "pixel_count_min",
                     "UMI_max", "class_df")
.runRctdArgs <- c("max_multi_types", "confidence_threshold",
                  "doublet_threshold")

## The non-NULL tuning entries of `rctd` among `which`, as spacexr takes
## them (class_df back to a data.frame).
.spxTuning <- function(rctd, which) {
    out <- vector("list", length(which))
    names(out) <- which
    for (k in which) out[k] <- list(rctd[[k]])
    out <- out[!vapply(out, is.null, logical(1))]
    if (!is.null(out$class_df))
        out$class_df <- data.frame(class = unname(out$class_df),
                                   row.names = names(out$class_df))
    out
}

## Call spacexr::<fname> with named arguments, by symbol: do.call() would
## inline the objects into the call, which every condition raised in the
## function itself then carries and .withWarnings() would deparse.
.spxCall <- function(fname, args) {
    env <- list2env(args, parent = baseenv())
    fun <- call("::", as.name("spacexr"), as.name(fname))
    syms <- lapply(names(args), as.name)
    names(syms) <- names(args)
    eval(as.call(c(list(fun), syms)), env)
}

## The "once" reference subsample: the ref_UMI_min filter createRctd
## applies, then at most n_max cells of each type, drawn as spacexr's
## maybeDownsample draws them (types in level order, sample() without
## replacement), but a single time for the whole fit.
.downsampleOnce <- function(ref_counts, labels, ref_UMI_min, n_max) {
    ok <- which(Matrix::colSums(ref_counts) >= ref_UMI_min)
    lab <- droplevels(labels[ok])
    if (!length(ok) || max(table(lab)) <= n_max)
        return(list(cells = colnames(ref_counts)[ok], sampled = FALSE))
    lv <- levels(lab)
    pick <- vector("list", length(lv))
    for (i in seq_along(lv)) {
        w <- ok[lab == lv[i]]
        pick[[i]] <- if (length(w) > n_max) w[sample.int(length(w), n_max)] else w
    }
    list(cells = colnames(ref_counts)[unlist(pick, use.names = FALSE)],
         sampled = TRUE)
}

.rctdKey <- function(counts, xy, ref_counts, labels, tiles, rctd, umi, umis)
    paste0("rctd_", .hashKey(list(counts = counts, xy = xy,
                                  ref_counts = ref_counts, labels = labels,
                                  tiles = tiles, rctd = .rctdKeyParams(rctd),
                                  UMI_min = umi, UMI_min_sigma = umis)))

## Before 0.0.4 the grid, tiles and pooled fit were written to the top of
## the cache directory and found by name alone. They are never used now,
## since nothing says what inputs produced them; say how to adopt them.
.legacyCacheCheck <- function(cache, rkey) {
    old <- file.path(cache$dir, c("tiles.rds", "tiles", "pooled.rds"))
    old <- old[file.exists(old)]
    if (length(old) && !file.exists(file.path(cache$dir, rkey)))
        warning("cache directory '", cache$dir, "' holds an RCTD fit ",
                "written before spatialDataJourneys 0.0.4 (",
                paste(basename(old), collapse = ", "), "), which is not ",
                "used because nothing records its inputs. If it was made ",
                "from these same inputs, move those files into '",
                file.path(cache$dir, rkey), "' to reuse it.", call. = FALSE)
    invisible(old)
}

## Rows of a cells x types weight matrix whose sum is off 1 by more than
## rounding. A non-finite sum, e.g. an all-zero row later divided by its
## sum, counts as off.
.weightsOffOne <- function(w, tol = sqrt(.Machine$double.eps)) {
    dev <- abs(rowSums(w) - 1)
    bad <- !is.finite(dev) | dev > tol
    list(n = sum(bad), max = if (any(bad)) max(dev) else max(dev, 0),
         tol = tol)
}

## RCTD reports the fitted platform-effect scale on stdout or stderr
## depending on build. The Bioconductor fork also returns it in
## metadata(rr)$internal_vars$sigma; older builds do not, so both streams
## are captured around the call. The object's value is preferred, the log
## is the fallback, and the log is kept either way since it holds the
## sigma search and its likelihoods.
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
            .spxCall("runRctd", c(list(rctd_data = rd,
                                       rctd_mode = rctd$rctd_mode,
                                       max_cores = rctd$max_cores),
                                  .spxTuning(rctd, .runRctdArgs))),
            message = collect),
        type = "output")
    lines <- sub("\n$", "", c(so, box$v[seq_len(box$n)]))
    hit <- grep("sigma", lines, ignore.case = TRUE, value = TRUE)
    sig_log <- NA_real_
    if (length(hit)) {
        num <- regmatches(hit[length(hit)],
                          regexpr("[0-9]*\\.?[0-9]+", hit[length(hit)]))
        if (length(num)) sig_log <- as.numeric(num)
    }
    sig_obj <- S4Vectors::metadata(rr)$internal_vars$sigma
    if (length(sig_obj) == 1L && is.numeric(sig_obj)) {
        sig <- sig_obj; src <- "object"
    } else {
        sig <- sig_log; src <- if (is.na(sig_log)) "none" else "log"
    }
    list(rr = rr, sigma = sig, sigma_log = sig_log, sigma_source = src,
         log = lines)
}

## Warnings raised while a stage runs are recorded where they arise and
## muffled there. rctdSplitTiled() keeps them in metadata(x)$warnings and
## re-signals each distinct one once at the end, so a run of hours says
## what warned, where and how often, rather than "There were N warnings".
## `expr` is a promise, forced inside the handler, in the caller's frame.
.withWarnings <- function(expr) {
    box <- new.env(parent = emptyenv())
    box$n <- 0L
    box$v <- character(16L)
    val <- withCallingHandlers(expr, warning = function(w) {
        box$n <- box$n + 1L
        if (box$n > length(box$v)) length(box$v) <- 2L * length(box$v)
        cl <- conditionCall(w)
        box$v[box$n] <- if (is.null(cl)) conditionMessage(w) else
            paste0("In ", deparse(cl, nlines = 1L)[1], ": ", conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = val, warnings = box$v[seq_len(box$n)])
}

## One data.frame of warnings for a stage, possibly with no rows.
.warnFrame <- function(stage, tile, msgs)
    data.frame(stage = rep(stage, length(msgs)), tile = rep(tile, length(msgs)),
               message = msgs, stringsAsFactors = FALSE)

## Re-signal recorded warnings, one per distinct stage and message, with
## the number of times and the tiles it came from.
.resignal <- function(wf, max_shown = 10L) {
    if (!nrow(wf)) return(invisible(NULL))
    key <- paste(wf$stage, wf$message, sep = "\r")
    u <- unique(key)
    for (k in utils::head(u, max_shown)) {
        i <- key == k
        tl <- unique(wf$tile[i])
        warning(sprintf("%s, %d time(s)%s: %s", wf$stage[i][1], sum(i),
                        if (all(is.na(tl))) "" else sprintf(" in %d tile(s), first %s",
                            length(tl), tl[1]),
                        wf$message[i][1]), call. = FALSE)
    }
    if (length(u) > max_shown)
        warning(length(u) - max_shown, " further distinct warning(s); see ",
                "metadata(x)$warnings", call. = FALSE)
    invisible(NULL)
}

#' Deconvolve and purify a section over resumable tiles
#'
#' Fits RCTD tile by tile, pools the tiles, and optionally purifies the
#' pooled result with SPLIT. Each tile is cached on completion, so a run
#' interrupted at any point resumes without recomputing finished work.
#'
#' The section is used as it comes, typically \code{table(sd)} for a
#' \code{SpatialData} object \code{sd}: a \link[SingleCellExperiment:SingleCellExperiment]{SingleCellExperiment}
#' whose counts are assay \code{"X"} and whose cell coordinates are
#' \code{reducedDim(, "spatial")}. A \link[SpatialExperiment:SpatialExperiment]{SpatialExperiment} with
#' a \code{counts} assay and \code{spatialCoords} works equally. No
#' conversion step is needed or wanted.
#'
#' \strong{Coordinate space.} Coordinates are used as the object carries
#' them. For a Xenium table they are in the intrinsic space, which is
#' already microns. The store's transformation to \code{"global"} is a
#' scale of 4.706, \code{1 / 0.2125}, the reciprocal of the pixel size, so
#' \code{"global"} is image pixels; applying it would rescale every
#' distance, so it is not applied. \code{CTunit()} returns the NGFF
#' placeholder \code{"unit"} and is no guide.
#'
#' The result is the input object, of the same class, restricted to the
#' fitted cells and the genes shared with the reference, following a
#' convention rather than a new class: the input's assays and
#' \code{colData} are kept, a \code{purified} assay is added when
#' purification ran, and \code{colData} gains columns \code{tile},
#' \code{spot_class}, \code{first_type}, \code{second_type},
#' \code{split_applied}, and \code{weights} as a cells-by-types matrix
#' column, which inherits subsetting for free. RCTD's other per-cell
#' outputs are kept alongside, prefixed \code{rctd_}: \code{first_class},
#' \code{second_class}, \code{conv_all}, \code{conv_doublet},
#' \code{min_score}, \code{singlet_score}, and the matrix columns
#' \code{weights_full} and \code{weights_unconfident}.
#' Assays and \code{reducedDims} are returned in memory, realised if
#' \code{x} held them out of memory (as a store read by devel spatialdataR
#' does), so \code{saveRDS()} accepts the result.
#'
#' Per-tile diagnostics -- cells, timings, \code{sigma}, where sigma was
#' read from, and peak memory -- are in \code{metadata(x)$tiles}. Per-tile
#' RCTD state is in \code{metadata(x)$rctd_tiles}, a list by tile of
#' \code{config}, \code{proportions} (the fitted platform effect),
#' \code{gene_list_reg}, \code{gene_list_bulk}, \code{cell_type_info}
#' and \code{log}, RCTD's console output including the sigma search. The
#' reference's own history is in \code{metadata(x)$reference_journey}.
#'
#' \strong{Warnings.} Warnings raised by \code{createRctd}, \code{runRctd}
#' and SPLIT are recorded as they arise, with the stage and tile, in
#' \code{metadata(x)$warnings}, a data.frame with columns \code{stage},
#' \code{tile} and \code{message}. They are not printed then. At the end,
#' each distinct one is signalled once, with its count. The tile cache
#' keeps each tile's warnings, so a resumed run reports them too.
#' \code{metadata(x)$tiles$warnings} counts them per tile, and is
#' \code{NA} for a tile cached by a version before 0.0.21.
#'
#' Only fitted cells are returned; cells the fit rejected for depth are
#' absent, and their number is recorded in the journey. Where purification
#' was restricted by \code{splitParams(cell_classes=)}, cells outside those
#' classes carry their raw counts in the \code{purified} assay and
#' \code{split_applied} is \code{FALSE}, so no cell silently acquires a
#' purified profile it never received.
#'
#' \strong{This function is not deterministic.} RCTD (spacexr's
#' \code{chooseSigmaC}) estimates each tile's \code{sigma} from a random
#' sample of \code{N_fit = 1000} cells, drawn with \code{sample()} from the
#' caller's random number stream. A different sample can select a
#' different \code{sigma}, hence a different likelihood table, and cells
#' near a decision boundary change \code{spot_class} or \code{first_type};
#' SPLIT, being deterministic given the weights, inherits the change. On
#' the 24-tile PDAC section, two unseeded runs chose the same \code{sigma}
#' in 9 tiles, where no cell changed class, and \code{sigma}s 0.01--0.06
#' apart in 15, where 389 of 217,244 cells did. Second, when any reference
#' type has more than 10,000 cells, \code{createRctd} (spacexr's
#' \code{maybeDownsample}) draws at most 10,000 of each type with
#' \code{sample()}, once per tile, and warns that it did. Each tile is
#' then fitted against its own random subset of the reference, so its
#' profiles and DE genes differ a little from the next tile's. With the
#' Wu breast atlas, 100,064 cells in 9 types, 60,351 cells are kept per
#' tile. \code{rctdParams(downsample = "once")} draws the subsample a
#' single time instead, before the first tile, so that every tile shares
#' it; the kept cells are then in \code{metadata(x)$ref_cells_kept}. Or
#' raise \code{ref_n_cells_max} above the largest type to keep every cell.
#' This function does not
#' set a seed. To reproduce a result, call \code{set.seed()} immediately
#' before \code{rctdSplitTiled()}; the seed then belongs in your script,
#' next to the call.
#'
#' \strong{Interrupted runs stay reproducible.} Tiles draw from the stream
#' in order, so each cached tile also saves \code{.Random.seed} as its fit
#' left it. On resume, before fitting the first tile not in the cache,
#' the state saved by the tile before it is restored, and when every tile
#' is cached the last tile's state is restored before returning. A run
#' that is interrupted and resumed therefore gives the same result, and
#' leaves the stream in the same place, as one that was not, whatever the
#' stream was doing in between. This restores the state your seed
#' produced; it does not choose a seed. Tile files written before 0.0.3
#' carry no state; resuming past them warns, and the journey says so.
#'
#' @param x the section: a \link[SingleCellExperiment:SingleCellExperiment]{SingleCellExperiment} such as
#'   \code{table()} of a \code{SpatialData} object, or a
#'   \link[SpatialExperiment:SpatialExperiment]{SpatialExperiment}.
#' @param reference a reference from \code{\link{cellTypeReference}}.
#' @param tiles a specification from \code{\link{tileGrid}} and relatives.
#' @param rctd parameters from \code{\link{rctdParams}}.
#' @param split parameters from \code{\link{splitParams}}.
#' @param cache from \code{\link{tileCache}}.
#' @param validate run \code{\link{validateReference}} first. Leave this on:
#'   it turns a failure that would otherwise surface on the first tile into
#'   one that surfaces in seconds.
#' @param verbose report progress and resident memory per tile.
#' @return An object of the class of \code{x}; see Details.
#' @examples
#' ## A complete fit on simulated data takes about 20 s, so it is not run
#' ## by R CMD check. inst/scripts/make-toy-fit.R saves the same fit for the
#' ## examples of cellTypeQC() and purificationAudit().
#' \donttest{
#' if (requireNamespace("spacexr", quietly = TRUE) &&
#'     requireNamespace("SPLIT", quietly = TRUE)) {
#'     set.seed(1)                         # RCTD samples cells to choose sigma
#'     types <- c("A", "B", "C")
#'     prof <- matrix(0.5, 60, 3, dimnames = list(paste0("g", 1:60), types))
#'     for (k in 1:3) prof[(k - 1) * 20 + 1:20, k] <- 8
#'     lab <- rep(types, each = 40)
#'     ref <- cellTypeReference(
#'         matrix(rpois(60 * 120, prof[, lab]), 60,
#'                dimnames = list(rownames(prof), paste0("r", 1:120))),
#'         lab, source = "toy")
#'     truth <- sample(types, 300, replace = TRUE)
#'     x <- SingleCellExperiment::SingleCellExperiment(
#'         list(counts = matrix(rpois(60 * 300, prof[, truth]), 60,
#'                              dimnames = list(rownames(prof), paste0("c", 1:300)))),
#'         reducedDims = list(spatial = cbind(x = runif(300, 0, 100),
#'                                            y = runif(300, 0, 100))))
#'     fit <- rctdSplitTiled(x, ref, tiles = tileGrid(1, 1),
#'                           rctd = rctdParams(ref_UMI_min = 0, max_cores = 1),
#'                           cache = tileCache(file.path(tempdir(), "toy_cache")))
#'     print(table(truth = truth[match(colnames(fit), colnames(x))],
#'                 call = fit$first_type))
#'     print(journey(fit))
#' }
#' }
#' @export
rctdSplitTiled <- function(x, reference,
                           tiles = tileGrid(6L, 4L),
                           rctd = rctdParams(),
                           split = splitParams(),
                           cache = tileCache(),
                           validate = TRUE,
                           verbose = TRUE) {
    .assertCells(x)
    .assertReference(reference)
    .needSpacexrFork()
    if (isTRUE(split$run)) .needPkg("SPLIT", "purify the deconvolution result")

    dir.create(cache$dir, showWarnings = FALSE, recursive = TRUE)

    an  <- .countsName(x)
    cnt <- .asDgC(SummarizedExperiment::assay(x, an))
    xy  <- .coordsOf(x)
    added <- c("tile", "spot_class", "first_type", "second_type",
               "split_applied", "weights", paste0("rctd_", .rctdExtra))
    clash <- intersect(added, colnames(SummarizedExperiment::colData(x)))
    if (length(clash))
        stop("colData(x) already has ", paste(clash, collapse = ", "),
             "; is x already a fitted result?", call. = FALSE)
    depth <- Matrix::colSums(cnt)

    refm <- SummarizedExperiment::assay(reference, "counts")
    g <- intersect(rownames(refm), rownames(cnt))
    if (!length(g))
        stop("reference and experiment share no genes", call. = FALSE)
    .say(verbose, "%d shared genes; %d panel genes absent from the reference",
         length(g), length(setdiff(rownames(cnt), g)))

    if (validate) validateReference(reference, panel = rownames(cnt),
                                    rctd = rctd, verbose = verbose)

    ## Depth floors scale with the data when not supplied: a fixed default
    ## tuned for one platform's depth is wrong on another's.
    umi <- rctd$UMI_min
    if (is.null(umi)) umi <- max(10, floor(stats::quantile(depth, 0.02)))
    umis <- rctd$UMI_min_sigma
    if (is.null(umis)) umis <- max(25, floor(stats::median(depth) / 2))
    .say(verbose, "UMI_min = %d, UMI_min_sigma = %d", umi, umis)

    lab <- factor(SummarizedExperiment::colData(reference)[[.labelCol(reference)]])
    if (!is.null(rctd$class_df)) {
        miss <- setdiff(levels(lab), names(rctd$class_df))
        if (length(miss))
            stop("rctdParams(class_df =) has no class for reference type(s) ",
                 paste(miss, collapse = ", "), call. = FALSE)
    }
    ref_se <- SummarizedExperiment::SummarizedExperiment(
        assays  = list(counts = refm[g, , drop = FALSE]),
        colData = S4Vectors::DataFrame(cell_type = lab,
                                       row.names = colnames(refm)))

    ## The grid, tiles and pooled fit live in a subdirectory named by a
    ## digest of everything the fit depends on, so changing the reference,
    ## the parameters, the cells or the tiling starts a new fit rather than
    ## resuming a stale one.
    rkey <- .rctdKey(cnt[g, , drop = FALSE], xy, refm[g, , drop = FALSE],
                     lab, tiles, rctd, umi, umis)
    .legacyCacheCheck(cache, rkey)
    fcache <- cache
    fcache$dir <- file.path(cache$dir, rkey)
    tdir <- file.path(fcache$dir, "tiles")
    dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
    .say(verbose, "RCTD cache entry %s", rkey)

    ## The tiling is cached too, so a resumed run uses the same partition
    ## the finished tiles were computed under.
    tl <- .cached(fcache, "tiles", makeTiles(xy, tiles), verbose)
    .say(verbose, "%d tiles, %d-%d cells each", length(tl),
         min(lengths(tl)), max(lengths(tl)))

    ## RCTD draws from the caller's random number stream (the sigma
    ## search samples cells), so each tile saves the stream's state after
    ## its fit. Resuming past cached tiles restores the state the last of
    ## them left, which is where an uninterrupted run would stand. Nothing
    ## here seeds the stream; the caller does that, once, before the call.
    rng_pending <- NULL        # list(state) from the last cached step read

    ## downsample = "once": one reference subsample for every tile, drawn
    ## before the first tile and cached with the fit, with the stream's
    ## state after the draw, like a tile.
    ds_note <- NULL
    ds <- NULL
    if (identical(rctd$downsample, "once")) {
        fds <- file.path(fcache$dir, "ref_cells.rds")
        if (cache$resume && file.exists(fds)) {
            ds <- readRDS(fds)
            rng_pending <- list(ds$rng_after)
            .say(verbose, "reference subsample from cache")
        } else {
            ds <- .downsampleOnce(refm[g, , drop = FALSE], lab,
                                  rctd$ref_UMI_min, rctd$ref_n_cells_max)
            ds$rng_after <- .rngGet()
            if (cache$resume) .saveAtomic(ds, fds)
        }
        ref_se <- ref_se[, ds$cells]
        ds_tab <- table(droplevels(lab[match(ds$cells, colnames(refm))]))
        ds_note <- sprintf("reference downsampled once%s: %d cells (%s)",
            if (ds$sampled) "" else " (no type over the cap, none drawn)",
            length(ds$cells),
            paste(sprintf("%s %d", names(ds_tab), as.integer(ds_tab)),
                  collapse = ", "))
        .say(verbose, "%s", ds_note)
    }

    nt <- length(tl)
    diag_cells <- integer(nt); diag_create <- numeric(nt)
    diag_run <- numeric(nt); diag_sigma <- numeric(nt); diag_rss <- numeric(nt)
    diag_sigma_log <- numeric(nt); diag_sigma_src <- character(nt)
    diag_warn <- integer(nt)
    warn_tiles <- vector("list", nt)
    rstate <- vector("list", nt)
    names(rstate) <- names(tl)
    rng_restored <- 0L
    rng_missing <- 0L          # resume points with no saved state
    for (k in seq_len(nt)) {
        nm <- names(tl)[k]
        f <- file.path(tdir, paste0(nm, ".rds"))
        if (cache$resume && file.exists(f)) {
            tr <- readRDS(f)
            diag_cells[k] <- length(tl[[k]]); diag_create[k] <- tr$secs[["create"]]
            diag_run[k] <- tr$secs[["run"]]
            diag_sigma[k] <- if (is.null(tr$sigma)) NA_real_ else tr$sigma
            diag_sigma_log[k] <- if (is.null(tr$sigma_log)) NA_real_ else
                tr$sigma_log
            diag_sigma_src[k] <- if (is.null(tr$sigma_source)) NA_character_
                else tr$sigma_source
            diag_rss[k] <- if (is.null(tr$rss_mb)) NA_real_ else tr$rss_mb
            ## tiles cached before 0.0.21 did not record their warnings
            if (is.null(tr$warnings)) {
                diag_warn[k] <- NA_integer_
            } else {
                diag_warn[k] <- nrow(tr$warnings)
                warn_tiles[k] <- list(tr$warnings)
            }
            rstate[k] <- list(tr$state)
            rng_pending <- if ("rng_after" %in% names(tr))
                list(tr$rng_after) else list(.rngMissing)
            rm(tr)
            .say(verbose, "skip %s (done)", nm)
            next
        }
        if (!is.null(rng_pending)) {
            if (identical(rng_pending[[1]], .rngMissing)) {
                rng_missing <- rng_missing + 1L
            } else {
                .rngPut(rng_pending[[1]])
                rng_restored <- rng_restored + 1L
            }
            rng_pending <- NULL
        }
        ix <- tl[[k]]
        t1 <- system.time(
            cw <- .withWarnings(.spxCall("createRctd", c(list(
                spatial_experiment = SpatialExperiment::SpatialExperiment(
                    assays = list(counts = cnt[g, ix, drop = FALSE]),
                    colData = S4Vectors::DataFrame(
                        row.names = colnames(cnt)[ix]),
                    spatialCoords = xy[ix, , drop = FALSE]),
                reference_experiment = ref_se, cell_type_col = "cell_type",
                require_int = rctd$require_int,
                UMI_min = umi, UMI_min_sigma = umis,
                ref_UMI_min = rctd$ref_UMI_min,
                ref_n_cells_min = rctd$ref_n_cells_min,
                ref_n_cells_max = if (is.null(rctd$ref_n_cells_max)) 10000L
                                  else rctd$ref_n_cells_max),
                .spxTuning(rctd, .createRctdArgs)))))[["elapsed"]]
        rd <- cw$value
        t2 <- system.time(rw <- .withWarnings(.runWithSigma(rd, rctd)))[["elapsed"]]
        fit <- rw$value
        rr <- fit$rr
        tw <- rbind(.warnFrame("createRctd", nm, cw$warnings),
                    .warnFrame("runRctd", nm, rw$warnings))

        rcd <- SummarizedExperiment::colData(rr)
        keep <- intersect(c("spot_class", "first_type", "second_type",
                            .rctdExtra), colnames(rcd))
        wa <- intersect(.rctdWeights, SummarizedExperiment::assayNames(rr))
        ws <- vector("list", length(wa))
        names(ws) <- wa
        for (a in wa)
            ws[[a]] <- as.matrix(SummarizedExperiment::assay(rr, a))
        rstate[k] <- list(.rctdState(rr, fit$log))
        rng_after <- .rngGet()
        rss <- .rss_mb()
        .saveAtomic(list(
            cells   = colnames(rr),
            cd      = as.data.frame(rcd[, keep, drop = FALSE]),
            weights = ws,
            sigma   = fit$sigma,
            sigma_log = fit$sigma_log,
            sigma_source = fit$sigma_source,
            state   = rstate[[k]],
            rng_after = rng_after,
            rss_mb  = rss,
            warnings = tw,
            secs    = c(create = t1, run = t2)), f)

        diag_cells[k] <- length(ix); diag_create[k] <- t1; diag_run[k] <- t2
        diag_sigma[k] <- fit$sigma; diag_rss[k] <- rss
        diag_sigma_log[k] <- fit$sigma_log
        diag_sigma_src[k] <- fit$sigma_source
        diag_warn[k] <- nrow(tw)
        warn_tiles[k] <- list(tw)
        .say(verbose, "%s: %d cells, createRctd %.0fs, runRctd %.0fs, sigma %s%s",
             nm, length(ix), t1, t2,
             if (is.na(fit$sigma)) "?" else format(fit$sigma),
             if (nrow(tw)) sprintf(", %d warning(s)", nrow(tw)) else "")
        rm(rd, rr, fit, cw, rw); gc()
    }
    ## A run that ends on cached tiles leaves the stream where an
    ## uninterrupted run would, so code after the call is reproducible too.
    if (!is.null(rng_pending)) {
        if (identical(rng_pending[[1]], .rngMissing)) {
            rng_missing <- rng_missing + 1L
        } else {
            .rngPut(rng_pending[[1]])
            rng_restored <- rng_restored + 1L
        }
    }
    if (rng_missing)
        warning("resumed past cached tiles that carry no saved random ",
                "number state (written by an older version); results ",
                "after them are not reproducible against an ",
                "uninterrupted run", call. = FALSE)

    tdiag <- S4Vectors::DataFrame(
        tile = names(tl), cells = diag_cells, create_s = diag_create,
        run_s = diag_run, sigma = diag_sigma, sigma_log = diag_sigma_log,
        sigma_source = diag_sigma_src, peak_rss_mb = diag_rss,
        warnings = diag_warn)

    ## Pooling. Tiles can see different cell-type subsets, so weight
    ## matrices are padded to the union before binding.
    pooled <- .cached(fcache, "pooled", {
        cds <- vector("list", nt)
        ws <- lapply(stats::setNames(.rctdWeights, .rctdWeights),
                     function(a) vector("list", nt))
        for (k in seq_len(nt)) {
            tr <- readRDS(file.path(tdir, paste0(names(tl)[k], ".rds")))
            cds[[k]] <- data.frame(cell = tr$cells, tile = names(tl)[k],
                                   tr$cd, stringsAsFactors = FALSE)
            ## a tile cached before all three weight assays were kept
            ## holds a bare matrix
            tw <- if (is.list(tr$weights)) tr$weights else
                list(weights = tr$weights)
            for (a in names(tw)) ws[[a]][k] <- list(tw[[a]])
            rm(tr)
        }
        ## a weight assay is pooled only when every tile has it
        ws <- ws[vapply(ws, function(l) !any(vapply(l, is.null, NA)), NA)]
        list(cd = do.call(rbind, cds), weights = lapply(ws, .padBind))
    }, verbose)

    cd <- pooled$cd
    cells <- cd$cell
    Ws <- lapply(pooled$weights, function(m) t(m)[cells, , drop = FALSE])
    W <- Ws$weights                                       # cells x types
    .say(verbose, "pooled: %d of %d cells fitted (%d rejected for depth)",
         length(cells), ncol(cnt), ncol(cnt) - length(cells))

    raw <- cnt[g, cells, drop = FALSE]
    pur <- NULL
    woff <- NULL
    skey <- NULL
    split_applied <- rep(FALSE, length(cells))
    split_warn <- .warnFrame("SPLIT", NA_character_, character(0))

    if (isTRUE(split$run)) {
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
        ## Keyed on everything SPLIT receives, so changing its parameters,
        ## the reference, or the fit it purifies cannot return a stale
        ## result from the same cache directory.
        skey <- paste0("split_", .hashKey(args))
        sp <- .cached(cache, skey, {
            ## SPLIT warns when any row sum is not exactly 1, so rounding
            ## of order 1e-16 trips it on a few hundred cells of a section.
            ## Check with a tolerance here; muffle SPLIT's warning only
            ## when this check is clean, so a genuine failure still warns
            ## twice, once precisely.
            off <- .weightsOffOne(W[sel, , drop = FALSE])
            sw <- .withWarnings({
                if (off$n)
                    warning(off$n, " cell(s) passed to SPLIT have weights not ",
                            "summing to 1; max deviation = ",
                            format(off$max, digits = 3), call. = FALSE)
                withCallingHandlers(
                    do.call(SPLIT::rctd_free_purify, args),
                    warning = function(w) {
                        if (!off$n && identical(conditionMessage(w),
                                                .splitSumWarning))
                            invokeRestart("muffleWarning")
                    })
            })
            list(out = sw$value, sel = sel, weights_off = off,
                 warnings = sw$warnings)
        }, verbose)
        ## a SPLIT result cached before 0.0.21 did not record its warnings
        if (!is.null(sp$warnings))
            split_warn <- .warnFrame("SPLIT", NA_character_, sp$warnings)

        sel <- sp$sel
        woff <- sp$weights_off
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

    ## The input object itself, restricted, so its class, assays, colData
    ## and metadata (journey included) carry through untouched.
    out <- .inMemory(x[g, cells], an, cnt[g, cells, drop = FALSE])
    if (!is.null(pur))
        SummarizedExperiment::assay(out, "purified") <- .asDgC(pur)
    out$tile <- cd$tile
    out$spot_class <- as.character(cd$spot_class)
    out$first_type <- as.character(cd$first_type)
    out$second_type <- if ("second_type" %in% colnames(cd))
        as.character(cd$second_type) else NA_character_
    out$split_applied <- split_applied
    out$weights <- W
    for (a in intersect(.rctdExtra, colnames(cd)))
        SummarizedExperiment::colData(out)[[paste0("rctd_", a)]] <- cd[[a]]
    for (a in setdiff(names(Ws), "weights"))
        SummarizedExperiment::colData(out)[[paste0("rctd_", a)]] <- Ws[[a]]

    wf <- do.call(rbind, c(warn_tiles[!vapply(warn_tiles, is.null, NA)],
                           list(split_warn)))
    rownames(wf) <- NULL
    S4Vectors::metadata(out)$tiles <- tdiag
    if (!is.null(ds)) S4Vectors::metadata(out)$ref_cells_kept <- ds$cells
    S4Vectors::metadata(out)$warnings <- wf
    S4Vectors::metadata(out)$rctd_tiles <- rstate
    S4Vectors::metadata(out)$reference_journey <- journey(reference)
    out <- .step(out, "rctdSplitTiled", c(
        sprintf("input %s, counts from assay '%s', coordinates from %s",
                class(x)[1], an, attr(xy, "source")),
        sprintf("tiles=%d (%s)", nt, tiles$kind),
        sprintf("rctd: %s", .fmtParams(rctd)),
        sprintf("UMI_min=%d UMI_min_sigma=%d (derived=%s)", umi, umis,
                is.null(rctd$UMI_min)),
        sprintf("rctd cache entry %s", rkey),
        ds_note,
        sprintf("split: %s", if (isTRUE(split$run)) .fmtParams(split) else "not run"),
        if (!is.null(skey)) sprintf("split cache entry %s", skey),
        if (rng_restored)
            sprintf("random number state restored from cache at %d resume point(s)",
                    rng_restored),
        if (rng_missing)
            sprintf("%d resume point(s) without saved random number state; not reproducible",
                    rng_missing),
        if (!is.null(woff))
            sprintf("weights passed to SPLIT: %d cell(s) off 1 by more than %.1e",
                    woff$n, woff$tol),
        if (nrow(wf))
            sprintf("%d warning(s) recorded in metadata(x)$warnings", nrow(wf)),
        if (anyNA(diag_warn))
            sprintf("%d tile(s) cached without their warnings", sum(is.na(diag_warn))),
        sprintf("%d of %d cells fitted", length(cells), ncol(cnt)),
        sprintf("sigma range %.2f-%.2f", min(diag_sigma, na.rm = TRUE),
                max(diag_sigma, na.rm = TRUE)),
        sprintf("%d shared genes", length(g))))
    .resignal(wf)
    out
}
