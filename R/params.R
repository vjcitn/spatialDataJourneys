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
#' peaked at 2 GB and finished in 2.6 minutes per tile.
#'
#' \code{ref_UMI_min} has no safe default, because the right value depends
#' on how much of the reference the panel covers. Check it with
#' \code{\link{validateReference}} rather than trusting any number here.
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
#' @return An \code{sdjParams} list.
#' @export
rctdParams <- function(UMI_min = NULL, UMI_min_sigma = NULL,
                       ref_UMI_min = 25, ref_n_cells_min = 10L,
                       require_int = FALSE, rctd_mode = "doublet",
                       max_cores = 2L) {
    v <- list(UMI_min = UMI_min, UMI_min_sigma = UMI_min_sigma,
              ref_UMI_min = ref_UMI_min, ref_n_cells_min = ref_n_cells_min,
              require_int = require_int, rctd_mode = rctd_mode,
              max_cores = max_cores)
    .mkParams(v, formals_defaults(rctdParams), "sdjRctdParams")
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
#' @param run whether to purify at all. \code{FALSE} returns the
#'   deconvolution result without a \code{purified} assay.
#' @param remove_residual_contamination see above.
#' @param cell_classes spot classes to purify. Restricting to confidently
#'   classified cells avoids the warning raised when weights do not sum to
#'   one; \code{NULL} purifies everything that was fitted.
#' @param belonging_threshold passed through when non-\code{NULL}.
#' @param extra further arguments for \code{rctd_free_purify}, as a list.
#' @return An \code{sdjParams} list.
#' @export
splitParams <- function(run = TRUE, remove_residual_contamination = TRUE,
                        cell_classes = c("singlet", "doublet_certain"),
                        belonging_threshold = NULL, extra = list()) {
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
#' @param dir directory for caches and per-tile results.
#' @param resume reuse tiles already on disk.
#' @return An \code{sdjParams} list.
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
