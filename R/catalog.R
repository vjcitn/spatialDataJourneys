#' References known to the package
#'
#' Lists the single-cell references the package has been used with. A
#' reference is a plain \code{SummarizedExperiment} (see
#' [cellTypeReference()]); this catalogue says only what is known about
#' each: where it comes from, the tissue, the label column, whether a Cell
#' Ontology anchor table is shipped (for [referenceCellTypes()] and
#' [cellTypeContext()]) and, where the package can fetch the data, the
#' function that does it.
#'
#' @return A \code{data.frame}, one row per reference: \code{name},
#'   \code{description}, \code{citation}, \code{tissue} (a UBERON CURIE),
#'   \code{label_column}, \code{n_types}, \code{anchors} (the name to pass
#'   as \code{ref} to [referenceCellTypes()], \code{NA} if none is
#'   shipped), \code{getter} (an exported function returning the data,
#'   \code{NA} if the package cannot fetch it) and \code{used_with}.
#' @seealso [referenceCellTypes()]
#' @examples
#' refs <- listReferences()
#' refs[, c("name", "tissue", "n_types", "anchors", "getter")]
#' ## the references that have an anchor table
#' refs$anchors[!is.na(refs$anchors)]
#' @export
listReferences <- function() {
    f <- system.file("extdata", "references.csv", package = "spatialDataJourneys")
    out <- utils::read.csv(f, stringsAsFactors = FALSE, na.strings = "")
    out$n_types <- as.integer(out$n_types)
    out
}

#' Fitted results known to the package
#'
#' Lists the fitted results the package can download: one row per fit of a
#' section against a reference by a method. [fitResult()] returns any of
#' them by section and reference, and [resourceCached()] takes an `id`.
#' Several results may share a section (one fit per reference), and later
#' a reference (one fit per method).
#'
#' Every result listed is an object a package function returned, the input
#' section with its results added as `colData` columns, saved with
#' `saveRDS()`. For `method` `"rctdSplitTiled"` that is RCTD in doublet
#' mode followed by SPLIT purification: see [rctdSplitTiled()].
#'
#' @return A `data.frame`, one row per result: `id`; `section`, the prefix
#'   of the store getter the section came from (`"her2posRep2"` for
#'   [her2posRep2Store()]); `method`, the function that made it;
#'   `reference`, a `name` in [listReferences()]; `label_column`, the
#'   reference labels fitted; `cells_fitted` and `cells_total`;
#'   `package_version`, the spatialDataJourneys version that ran the fit;
#'   `seed`, passed to `set.seed()` before the call (the methods are not
#'   deterministic); `fit_date`; `alias`, an older getter returning the
#'   same file (`NA` if none); and `recipe`, the file in the package
#'   source recording how it was made.
#' @seealso [fitResult()], [listReferences()]
#' @examples
#' res <- listResults()
#' res[, c("id", "section", "method", "reference", "cells_fitted")]
#' ## the fits of one section
#' res$reference[res$section == "her2posRep2"]
#' @export
listResults <- function() {
    f <- system.file("extdata", "results.csv", package = "spatialDataJourneys")
    out <- utils::read.csv(f, stringsAsFactors = FALSE, na.strings = "",
                           colClasses = c(package_version = "character",
                                          seed = "character"))
    out$cells_fitted <- as.integer(out$cells_fitted)
    out$cells_total <- as.integer(out$cells_total)
    out$seed <- as.integer(out$seed)
    out
}

#' Download a fitted result
#'
#' Returns the path of a fitted result listed by [listResults()], chosen by
#' section, reference and method. The first call downloads the `.rds` file
#' from the Open Storage Network (no egress charge) into the BiocFileCache
#' and checks its MD5; later calls return the cached path. Read it with
#' `readRDS()`.
#'
#' `reference` and `method` may be left out when only one result of the
#' section matches; otherwise the error lists the choices.
#'
#' @param section character(1), a `section` in [listResults()], such as
#'   `"her2posRep2"`; or a result's `id`, with `reference` and `method`
#'   left out.
#' @param reference character(1) or `NULL`, a `reference` in
#'   [listResults()] (a `name` in [listReferences()]).
#' @param method character(1) or `NULL`, the function that made the fit,
#'   such as `"rctdSplitTiled"`.
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the cached `.rds` file.
#' @seealso [listResults()]; [resourceCached()], which takes the result's
#'   `id`, for examples that should not download; `inst/scripts/fits/` for
#'   the HER2+ Rep2 fits.
#' @examples
#' ## choices are checked before any download
#' try(fitResult("her2posRep2"))
#' if (resourceCached("her2posRep2_rctd_flex")) {
#'     res <- readRDS(fitResult("her2posRep2", "flex"))
#'     print(table(res$spot_class))
#'     print(sort(table(res$first_type), decreasing = TRUE))
#' }
#' @export
fitResult <- function(section, reference = NULL, method = NULL,
                      bfc = NULL, force = FALSE) {
    .osnGet(.resultId(section, reference, method), bfc, force)
}

.resultId <- function(section, reference = NULL, method = NULL) {
    stopifnot(is.character(section), length(section) == 1L,
              is.null(reference) || (is.character(reference) && length(reference) == 1L),
              is.null(method) || (is.character(method) && length(method) == 1L))
    res <- listResults()
    if (is.null(reference) && is.null(method) && section %in% res$id)
        return(section)
    if (!section %in% res$section)
        stop("no fitted result for section ", sQuote(section), "; known: ",
             paste(unique(res$section), collapse = ", "), call. = FALSE)
    ok <- res$section == section &
        (is.null(reference) | res$reference %in% reference) &
        (is.null(method) | res$method %in% method)
    if (sum(ok) == 1L) return(res$id[ok])
    sec <- res[res$section == section, ]
    stop(if (any(ok)) "several" else "no", " fitted results for section ",
         sQuote(section),
         if (!is.null(reference)) paste0(", reference ", sQuote(reference)),
         if (!is.null(method)) paste0(", method ", sQuote(method)),
         "; this section has: ",
         paste0("reference = \"", sec$reference, "\", method = \"",
                sec$method, "\"", collapse = "; "), call. = FALSE)
}
