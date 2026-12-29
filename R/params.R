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
        fv <- if (is.character(v)) v else format(v)
        if (!is.null(names(v))) fv <- paste(names(v), fv, sep = ":")
        cat(sprintf("  %-24s %s%s\n", k,
                    paste(fv, collapse = ", "),
                    if (chg) "   *" else ""))
    }
    if (any(vapply(names(x), function(k)
        !(k %in% names(d)) || !identical(x[[k]], d[[k]]), logical(1))))
        cat("  (* differs from default)\n")
    invisible(x)
}

## NULL, or one finite number at least `lo`.
.optNum <- function(v, name, lo) {
    if (is.null(v)) return(invisible(NULL))
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < lo)
        stop("'", name, "' must be NULL or one finite number",
             if (is.finite(lo)) paste0(" >= ", lo), call. = FALSE)
    invisible(NULL)
}

## class_df as RCTD takes it (a data.frame, row names cell types, first
## column the class) or as a named character vector type -> class; kept
## as the vector, which prints and hashes simply.
.classMap <- function(cd) {
    if (is.null(cd)) return(NULL)
    if (is.data.frame(cd)) {
        if (!ncol(cd) || is.null(rownames(cd)))
            stop("'class_df' as a data.frame needs cell types as row names ",
                 "and the class in its first column", call. = FALSE)
        cd <- stats::setNames(as.character(cd[[1L]]), rownames(cd))
    }
    if (!is.character(cd) || is.null(names(cd)) || anyNA(cd) ||
        anyNA(names(cd)) || anyDuplicated(names(cd)) || any(names(cd) == ""))
        stop("'class_df' must map each cell type to a class: a named ",
             "character vector, or a data.frame with types as row names",
             call. = FALSE)
    cd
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
#' \strong{RCTD's own tuning parameters.} The parameters from
#' \code{confidence_threshold} on default to \code{NULL}, which means
#' spacexr's own default: the argument is not passed, so the installed
#' spacexr decides, and a fit at these defaults keeps the cache key it had
#' before they existed. Values given are passed unchanged and recorded in
#' the journey. The spacexr defaults quoted below are those of the
#' Bioconductor fork at the time of writing.
#'
#' In doublet mode every fitted cell is scored, as a negative
#' log-likelihood, under each candidate pair of types and each type
#' alone. Pairs within \code{confidence_threshold} (default 5) of the
#' best are near-ties. If neither type of the best pair is in every
#' near-tie, the cell is \code{"reject"}; if one is,
#' \code{"doublet_uncertain"}; if both, \code{"doublet_certain"}. A cell
#' whose best single type scores within \code{doublet_threshold} (default
#' 20) of the best pair becomes \code{"singlet"}, rejects excepted. A
#' larger \code{confidence_threshold} admits more near-ties and so more
#' rejects; a larger \code{doublet_threshold} more singlets. Both are on
#' the log-likelihood scale, whose differences grow with a cell's counts,
#' so the same values are stricter on shallow cells than on deep ones.
#' \code{class_df} groups types into classes for that test (by default
#' each type is its own class): a near-tie counts as containing a type
#' when it contains any type of the same class, so grouping related types
#' (say, all T-cell subtypes) turns their mutual ambiguity into a call.
#' Give it as a named character vector (type to class), or as RCTD's
#' data.frame with types as row names. \code{max_multi_types} (default 4)
#' is the most types per cell in \code{rctd_mode = "multi"}.
#'
#' Gene selection and the depth filter run per tile, on that tile's
#' counts. A gene seen fewer than \code{gene_obs_min} times (default 3) in
#' the tile is not considered. Genes enter the per-cell regression when, in
#' some type, mean normalised expression exceeds \code{gene_cutoff_reg}
#' (default 0.0002) and its natural-log fold change over the mean of the
#' other types exceeds \code{fc_cutoff_reg} (default 0.75);
#' \code{gene_cutoff} (0.000125) and \code{fc_cutoff} (0.5) select, the
#' same way, the larger bulk gene set used to estimate the platform effect.
#' A cell is fitted only if it has at least \code{pixel_count_min} (default
#' 10) counts over the bulk genes, besides \code{UMI_min}, and at most
#' \code{UMI_max} (default 2e7) counts. On a shallow panel
#' \code{pixel_count_min} is what removes most unfitted cells: on the 5K
#' breast section, 123,615 of the 159,259 unfitted cells.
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
#' @param confidence_threshold,doublet_threshold,max_multi_types passed
#'   to \code{runRctd} when not \code{NULL}; see \strong{RCTD's own
#'   tuning parameters}.
#' @param class_df a grouping of cell types into classes, passed to
#'   \code{createRctd} when not \code{NULL}; see \strong{RCTD's own tuning
#'   parameters}. Every type of the reference must appear in it.
#' @param gene_cutoff,fc_cutoff,gene_cutoff_reg,fc_cutoff_reg,gene_obs_min,pixel_count_min,UMI_max
#'   passed to \code{createRctd} when not \code{NULL}; see \strong{RCTD's
#'   own tuning parameters}.
#' @return An \code{sdjParams} list.
#' @examples
#' p <- rctdParams()
#' p
#' ## a starred line differs from the default
#' rctdParams(ref_UMI_min = 10)
#' ## one reference subsample shared by every tile
#' rctdParams(downsample = "once")
#' ## fewer rejects: a narrower band of near-tied pairs
#' rctdParams(confidence_threshold = 3)
#' ## call T-cell subtypes as one class when they cannot be told apart
#' rctdParams(class_df = c(CD4 = "T", CD8 = "T", B = "B", Myeloid = "Myeloid"))
#' @export
rctdParams <- function(UMI_min = NULL, UMI_min_sigma = NULL,
                       ref_UMI_min = 25, ref_n_cells_min = 10L,
                       require_int = FALSE, rctd_mode = "doublet",
                       max_cores = 2L, ref_n_cells_max = 10000L,
                       downsample = c("per_tile", "once"),
                       confidence_threshold = NULL, doublet_threshold = NULL,
                       max_multi_types = NULL, class_df = NULL,
                       gene_cutoff = NULL, fc_cutoff = NULL,
                       gene_cutoff_reg = NULL, fc_cutoff_reg = NULL,
                       gene_obs_min = NULL, pixel_count_min = NULL,
                       UMI_max = NULL) {
    downsample <- match.arg(downsample)
    stopifnot(is.numeric(ref_n_cells_max), length(ref_n_cells_max) == 1L,
              !is.na(ref_n_cells_max), ref_n_cells_max >= 1)
    ref_n_cells_max <- as.integer(ref_n_cells_max)
    .optNum(confidence_threshold, "confidence_threshold", 0)
    .optNum(doublet_threshold, "doublet_threshold", 0)
    .optNum(max_multi_types, "max_multi_types", 1)
    .optNum(gene_cutoff, "gene_cutoff", 0)
    .optNum(fc_cutoff, "fc_cutoff", -Inf)
    .optNum(gene_cutoff_reg, "gene_cutoff_reg", 0)
    .optNum(fc_cutoff_reg, "fc_cutoff_reg", -Inf)
    .optNum(gene_obs_min, "gene_obs_min", 0)
    .optNum(pixel_count_min, "pixel_count_min", 0)
    .optNum(UMI_max, "UMI_max", 1)
    class_df <- .classMap(class_df)
    v <- list(UMI_min = UMI_min, UMI_min_sigma = UMI_min_sigma,
              ref_UMI_min = ref_UMI_min, ref_n_cells_min = ref_n_cells_min,
              require_int = require_int, rctd_mode = rctd_mode,
              max_cores = max_cores, ref_n_cells_max = ref_n_cells_max,
              downsample = downsample,
              confidence_threshold = confidence_threshold,
              doublet_threshold = doublet_threshold,
              max_multi_types = max_multi_types, class_df = class_df,
              gene_cutoff = gene_cutoff, fc_cutoff = fc_cutoff,
              gene_cutoff_reg = gene_cutoff_reg, fc_cutoff_reg = fc_cutoff_reg,
              gene_obs_min = gene_obs_min, pixel_count_min = pixel_count_min,
              UMI_max = UMI_max)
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
