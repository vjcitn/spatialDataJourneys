## ---------------------------------------------------------------------
## The journey: one provenance mechanism for every object this package
## touches. Deliberately not a class. A journey is a DataFrame living in
## metadata(x)$journey, and any SummarizedExperiment-derived object can
## carry one, so a reference and a result record their history the same
## way and neither needs a validity method to enforce it.
## ---------------------------------------------------------------------

#' Provenance log carried by objects this package produces
#'
#' A journey is the record of operations that produced an object: one row
#' per step, with the time, the function responsible, and a compact
#' rendering of the decisions that step made. It is stored in
#' \code{metadata(x)$journey} so that it survives subsetting and is written
#' out with the object.
#'
#' @param x an object with \code{metadata}, typically a
#'   \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment} or \link[SpatialExperiment:SpatialExperiment]{SpatialExperiment}.
#' @return A \code{DataFrame} with columns \code{time}, \code{step} and
#'   \code{detail}, or \code{NULL} when the object carries no journey.
#' @examples
#' set.seed(1)
#' m <- matrix(rpois(60, 3), 10, 6,
#'             dimnames = list(paste0("g", 1:10), paste0("c", 1:6)))
#' ref <- cellTypeReference(m, rep(c("A", "B"), each = 3), source = "toy")
#' ## each exported function that changes an object appends one step
#' ref <- referencePCA(ref, ncomp = 2)
#' j <- journey(ref)
#' j$step
#' j$detail
#' @export
journey <- function(x) {
    md <- S4Vectors::metadata(x)
    if (is.null(md$journey)) return(NULL)
    md$journey
}

## Append a step. Internal: every exported function that changes an object
## calls this exactly once, at the point the decisions are known.
.step <- function(x, step, detail = "") {
    j <- S4Vectors::metadata(x)$journey
    new <- S4Vectors::DataFrame(
        time   = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
        step   = as.character(step),
        detail = paste(as.character(detail), collapse = "; "))
    S4Vectors::metadata(x)$journey <- if (is.null(j)) new else rbind(j, new)
    x
}

## Render a parameter list for a journey detail field. Keeps the log
## readable without serialising defaults nobody changed.
.fmtParams <- function(p, drop_defaults = TRUE) {
    if (!length(p)) return("")
    d <- attr(p, "defaults")
    keep <- names(p)
    if (drop_defaults && !is.null(d)) {
        same <- vapply(keep, function(k)
            k %in% names(d) && identical(p[[k]], d[[k]]), logical(1))
        keep <- keep[!same]
    }
    if (!length(keep)) return("all defaults")
    paste(vapply(keep, function(k) {
        v <- p[[k]]
        fv <- if (is.character(v)) v else format(v)
        paste0(k, "=", if (length(v) == 1 && is.null(names(v))) fv
               else if (!is.null(names(v)))
                   paste0("[", paste(names(v), fv, sep = ":",
                                     collapse = ","), "]")
               else paste0("[", paste(fv, collapse = ","), "]"))
    }, character(1)), collapse = ", ")
}

## Progress reporting with resident set size, which is the number that
## matters when a fit is one OOM away from thrashing a laptop.
.rss_mb <- function() {
    tryCatch(as.numeric(system(sprintf("ps -o rss= -p %d", Sys.getpid()),
                               intern = TRUE)) / 1024,
             error = function(e) NA_real_, warning = function(w) NA_real_)
}

.say <- function(verbose, fmt, ...) {
    if (!isTRUE(verbose)) return(invisible(NULL))
    message(sprintf("[%s | %5.0f MB] %s", format(Sys.time(), "%H:%M:%S"),
                    .rss_mb(), sprintf(fmt, ...)))
}
