## ---------------------------------------------------------------------
## Parameter objects. S3 lists, not S4 classes: they exist to keep the
## pipeline signature honest and to let the journey record only what was
## changed from the default, which is the part worth reading later.
## ---------------------------------------------------------------------

.mkParams <- function(values, defaults, subclass) {
    structure(values, defaults = defaults,
              class = c(subclass, "sdjParams", "list"))
}

#' @export
print.sdjParams <- function(x, ...) {
    cat(sprintf("<%s>\n", class(x)[1]))
    d <- attr(x, "defaults")
    for (k in names(x)) {
        v <- x[[k]]
        chg <- !(k %in% names(d)) || !identical(v, d[[k]])
        cat(sprintf("  %-24s %s%s\n", k,
                    paste(format(v), collapse = ", "),
                    if (chg) "   *" else ""))
    }
    if (any(vapply(names(x), function(k)
        !(k %in% names(d)) || !identical(x[[k]], d[[k]]), logical(1))))
        cat("  (* differs from default)\n")
    invisible(x)
}

#' Parameters for the RCTD fit
#'
#' Defaults here are the ones that survived a 235,000-cell section on a
#' 32 GB laptop, and two of them differ from what the fitting code would
#' otherwise use.
#'
#' \code{require_int = FALSE} because a multi-platform reference carries
#' estimated, non-integer counts from its plate-based constituents;
#' deconvolution needs within-cell proportionality, not integers.
#'
#' \code{max_cores = 2} because memory scales with cells per fork, not
#' with the number of forks: eight workers on tiles of around 10,000 cells
#' each reached 25 GB resident and began thrashing, while two workers
#' peaked at 2 GB and finished in 2.6 minutes per tile. The right value is
#' specific to the machine, the panel and the tile size: on a 5,101-gene
#' panel, four workers fitted a 10,000-cell tile 2.5 times faster than
#' one, and peaked at 7.8 GB over the five processes. Measure it with
#' \code{\link{rctdTiming}} before a long fit.
#'
#' On Windows, \code{max_cores} above 1 currently gives one worker: the
#' Bioconductor spacexr parallelises with \code{BiocParallel::MulticoreParam},
#' which cannot fork there and falls back to serial evaluation.
#'
#' \code{ref_UMI_min} has no safe default, because the right value depends
#' on how much of the reference the panel covers. Check it with
#' \code{\link{validateReference}} rather than trusting any number here.
#'
#' None of these parameters makes the fit deterministic: RCTD samples
#' cells at random to choose \code{sigma}. Set a seed before calling
#' \code{\link{rctdSplitTiled}} to reproduce a result; see its Details.
#'
#' \strong{Reference downsampling.} RCTD keeps at most
#' \code{ref_n_cells_max} cells of each reference type, drawn at random
#' after the \code{ref_UMI_min} filter. With \code{downsample =
#' "per_tile"} (the default, and spacexr's own behaviour) \code{createRctd}
#' draws them afresh in every tile, so tiles are fitted against different
#' subsets of the reference. With \code{"once"},
#' \code{\link{rctdSplitTiled}} draws them a single time, from the same
#' random number stream, before the first tile; every tile then uses the
#' same cells, and the draw is cached with the fit, so a resumed run uses
#' it too. Neither applies when no type exceeds \code{ref_n_cells_max}.
#' Raising \code{ref_n_cells_max} above the largest type avoids sampling
#' altogether, at the cost of memory and time in \code{createRctd}.
#'
#' @param UMI_min,UMI_min_sigma per-cell depth floors for the spatial data.
#'   \code{NULL} derives them from the observed depth distribution.
#' @param ref_UMI_min per-cell depth floor for the reference, applied after
#'   restriction to the shared panel genes.
#' @param ref_n_cells_min minimum cells per reference cell type.
#' @param require_int require integer counts.
#' @param rctd_mode fitting mode passed to \code{runRctd}; \code{"doublet"}
#'   assigns at most two types per cell and is what single-cell resolution
#'   platforms want.
#' @param max_cores workers per tile.
#' @param ref_n_cells_max most reference cells kept per type; see
#'   \strong{Reference downsampling}.
#' @param downsample \code{"per_tile"} or \code{"once"}; see
#'   \strong{Reference downsampling}.
#' @return An \code{sdjParams} list.
#' @examples
#' p <- rctdParams()
#' p
#' ## a starred line differs from the default
#' rctdParams(ref_UMI_min = 10)
#' ## one reference subsample shared by every tile
#' rctdParams(downsample = "once")
#' @export
rctdParams <- function(UMI_min = NULL, UMI_min_sigma = NULL,
                       ref_UMI_min = 25, ref_n_cells_min = 10L,
                       require_int = FALSE, rctd_mode = "doublet",
                       max_cores = 2L, ref_n_cells_max = 10000L,
                       downsample = c("per_tile", "once")) {
    downsample <- match.arg(downsample)
    stopifnot(is.numeric(ref_n_cells_max), length(ref_n_cells_max) == 1L,
              !is.na(ref_n_cells_max), ref_n_cells_max >= 1)
    ref_n_cells_max <- as.integer(ref_n_cells_max)
    v <- list(UMI_min = UMI_min, UMI_min_sigma = UMI_min_sigma,
              ref_UMI_min = ref_UMI_min, ref_n_cells_min = ref_n_cells_min,
              require_int = require_int, rctd_mode = rctd_mode,
              max_cores = max_cores, ref_n_cells_max = ref_n_cells_max,
              downsample = downsample)
    d <- formals_defaults(rctdParams)
    d$downsample <- d$downsample[1L]     # the match.arg() default
    d$ref_n_cells_max <- as.integer(d$ref_n_cells_max)
    .mkParams(v, d, "sdjRctdParams")
}

#' Parameters for SPLIT purification
#'
#' \code{remove_residual_contamination = TRUE} is the default on evidence:
#' with it \code{FALSE}, purification does not clean singlets at all --
#' cross-type contamination measured in singlet cells was unchanged to
#' three decimal places -- and its apparent removal came entirely from
#' doublets. With it \code{TRUE}, contamination in singlets goes to
#' exactly zero while genes that are genuine in their own cell type are
#' preserved bit-identically.
#'
#' \strong{Weight sums.} SPLIT 0.3.0 warns "Some deconvolution weights do
#' not sum to 1." whenever any row sum differs from 1 at all
#' (\code{method_agnostic_purification.R}, line 186), so floating-point
#' rounding of order \code{1e-16} triggers it on a few hundred cells of a
#' typical section. \code{\link{rctdSplitTiled}} checks the weights it passes
#' with tolerance \code{sqrt(.Machine$double.eps)}. If no cell exceeds it,
#' SPLIT's warning, and only that warning, is muffled. If any does, the
#' package warns with the count and largest deviation, and SPLIT's own
#' warning is let through as well. The count is recorded in the journey.
#'
#' @param run whether to purify at all. \code{FALSE} returns the
#'   deconvolution result without a \code{purified} assay.
#' @param remove_residual_contamination see above.
#' @param cell_classes spot classes to purify, from RCTD's
#'   \code{"singlet"}, \code{"doublet_certain"},
#'   \code{"doublet_uncertain"} and \code{"reject"}. The default purifies
#'   only cells whose composition RCTD is confident of. Add
#'   \code{"doublet_uncertain"} to purify those too, accepting that their
#'   second type, and so what is subtracted, may be wrong. \code{"reject"}
#'   cells have all-zero weights, and SPLIT empties rather than purifies
#'   them (0.3\% of counts kept on the PDAC section), so including them, or
#'   passing \code{NULL} for every fitted cell, is rarely wanted. Cells
#'   outside these classes keep raw counts, with \code{split_applied =
#'   FALSE}.
#' @param belonging_threshold passed through when non-\code{NULL}.
#' @param extra further arguments for \code{rctd_free_purify}, as a list.
#' @return An \code{sdjParams} list.
#' @examples
#' splitParams()
#' ## purify uncertain doublets too
#' splitParams(cell_classes = c("singlet", "doublet_certain", "doublet_uncertain"))
#' ## a misspelt class is an error, not a silently unpurified group
#' try(splitParams(cell_classes = "singlets"))
#' @export
splitParams <- function(run = TRUE, remove_residual_contamination = TRUE,
                        cell_classes = c("singlet", "doublet_certain"),
                        belonging_threshold = NULL, extra = list()) {
    ## a misspelt class would silently leave its cells unpurified
    rctd_classes <- c("singlet", "doublet_certain", "doublet_uncertain",
                      "reject")
    bad <- setdiff(cell_classes, rctd_classes)
    if (length(bad))
        stop("unknown cell_classes: ", paste(bad, collapse = ", "),
             "; RCTD's spot classes are ",
             paste(rctd_classes, collapse = ", "), call. = FALSE)
    v <- list(run = run,
              remove_residual_contamination = remove_residual_contamination,
              cell_classes = cell_classes,
              belonging_threshold = belonging_threshold, extra = extra)
    .mkParams(v, formals_defaults(splitParams), "sdjSplitParams")
}

#' Where tile results are cached, and whether to resume
#'
#' Each tile is written with write-then-rename, so a process killed
#' mid-write cannot leave a truncated file that the resume logic would
#' mistake for a finished tile.
#'
#' The SPLIT result is cached under a name derived from a digest of
#' everything passed to SPLIT -- counts, weights, reference means, primary
#' types and \code{\link{splitParams}} -- so changing any of them computes
#' a new entry rather than returning a stale one; the entry name is in the
#' journey. Likewise the tile grid, per-tile RCTD fits and pooled fit are
#' kept in a subdirectory \code{rctd_<digest>} named by a digest of the
#' section's counts and coordinates, the reference counts and labels, the
#' tiling and \code{\link{rctdParams}}, so one cache directory can hold
#' fits of several configurations and a changed input never resumes a
#' stale fit. The entry name is in the journey. The cache is for resuming
#' work; to share a result, save the returned object.
#'
#' Caches written before 0.0.4 kept the RCTD fit at the top of \code{dir},
#' found by name alone. They are not used, and a warning says which
#' subdirectory to move them into if they were made from the same inputs.
#'
#' @param dir directory for caches and per-tile results.
#' @param resume reuse tiles already on disk.
#' @return An \code{sdjParams} list.
#' @examples
#' cache <- tileCache(file.path(tempdir(), "sdj_cache"))
#' cache
#' ## pass it as rctdSplitTiled(..., cache = cache); resume = FALSE refits
#' tileCache(file.path(tempdir(), "sdj_cache"), resume = FALSE)
#' @export
tileCache <- function(dir = "sdj_cache", resume = TRUE) {
    v <- list(dir = dir, resume = resume)
    .mkParams(v, formals_defaults(tileCache), "sdjTileCache")
}

## Default values of a function's formals, for the "* differs from
## default" rendering and for trimming the journey.
formals_defaults <- function(f) {
    fm <- formals(f)
    out <- vector("list", length(fm))
    names(out) <- names(fm)
    for (i in seq_along(fm)) {
        ## single-bracket assignment of a wrapped value: `out[[i]] <- NULL`
        ## would DELETE the element and shift every later default by one,
        ## silently misaligning names against values.
        out[i] <- list(tryCatch(eval(fm[[i]], envir = environment(f)),
                                error = function(e) NULL))
    }
    out
}
