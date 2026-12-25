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
