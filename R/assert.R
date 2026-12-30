## ---------------------------------------------------------------------
## Conventions, checked at function entry. This is the price of adding no
## classes: validity is not enforced at construction, so each entry point
## asserts what it needs and says plainly what is missing.
## ---------------------------------------------------------------------

.labelCol <- function(ref) {
    lc <- S4Vectors::metadata(ref)$labelCol
    if (is.null(lc))
        stop("no labelCol in metadata(); build the reference with ",
             "cellTypeReference() or seuratToReference()", call. = FALSE)
    lc
}

.assertReference <- function(ref) {
    if (!methods::is(ref, "SummarizedExperiment"))
        stop("reference must be a SummarizedExperiment", call. = FALSE)
    if (!"counts" %in% SummarizedExperiment::assayNames(ref))
        stop("reference has no 'counts' assay", call. = FALSE)
    lc <- .labelCol(ref)
    if (!lc %in% colnames(SummarizedExperiment::colData(ref)))
        stop("labelCol '", lc, "' is not a column of colData(reference)",
             call. = FALSE)
    m <- SummarizedExperiment::assay(ref, "counts")
    if (is.null(rownames(m)) || is.null(colnames(m)))
        stop("reference counts must have both dimnames; createRctd() ",
             "rejects a matrix with NULL colnames", call. = FALSE)
    lab <- SummarizedExperiment::colData(ref)[[lc]]
    if (anyNA(lab))
        stop("reference labels contain NA", call. = FALSE)
    invisible(TRUE)
}

## The section is taken as it comes out of a SpatialData store's table --
## a SingleCellExperiment from spatialdataR, or a SpatialExperiment from
## elsewhere -- and not converted. These two resolve where its counts and
## coordinates are. A table read from Zarr names its assay "X" and keeps
## its coordinates in reducedDim "spatial", as AnnData does.
.countsName <- function(x) {
    an <- SummarizedExperiment::assayNames(x)
    hit <- intersect(c("counts", "X"), an)
    if (length(hit)) return(hit[1])
    if (length(SummarizedExperiment::assays(x)) && !length(an))
        stop("x has unnamed assays; name the counts, e.g. ",
             "assayNames(x)[1] <- \"counts\"", call. = FALSE)
    stop("x has no 'counts' or 'X' assay; assays are: ",
         paste(an, collapse = ", "), call. = FALSE)
}

## Coordinates are used in whatever space the object carries them. For a
## Xenium table that is the intrinsic space, already microns; the store's
## transformation to "global" is a scale of 1/0.2125 = 4.706, i.e. image
## pixels, and is deliberately not applied.
.coordsOf <- function(x, dimred = "spatial") {
    xy <- NULL
    if (methods::is(x, "SpatialExperiment") &&
        ncol(SpatialExperiment::spatialCoords(x)) >= 2L) {
        xy <- SpatialExperiment::spatialCoords(x)
        src <- "spatialCoords"
    } else if (dimred %in% SingleCellExperiment::reducedDimNames(x)) {
        xy <- SingleCellExperiment::reducedDim(x, dimred)
        src <- sprintf("reducedDim '%s'", dimred)
    }
    if (is.null(xy) || ncol(xy) < 2L)
        stop("x carries no cell coordinates: neither spatialCoords() nor ",
             "a reducedDim named '", dimred, "'", call. = FALSE)
    xy <- as.matrix(xy)[, 1:2, drop = FALSE]
    dimnames(xy) <- list(colnames(x), c("x", "y"))
    structure(xy, source = src)
}

.assertCells <- function(x) {
    if (!methods::is(x, "SingleCellExperiment"))
        stop("x must be a SingleCellExperiment or SpatialExperiment, such ",
             "as table() of a SpatialData object", call. = FALSE)
    .countsName(x)
    if (is.null(colnames(x)))
        stop("x must have colnames (cell identifiers)", call. = FALSE)
    invisible(TRUE)
}

## The result of rctdSplitTiled() is the input object with columns added,
## following a convention rather than a subclass, so the audit functions
## check it here.
.assertRctdSplit <- function(x, need_purified = FALSE) {
    .assertCells(x)
    cd <- SummarizedExperiment::colData(x)
    want <- c("tile", "spot_class", "first_type", "weights")
    miss <- setdiff(want, colnames(cd))
    if (length(miss))
        stop("colData(x) is missing ", paste(miss, collapse = ", "),
             "; x does not look like rctdSplitTiled() output", call. = FALSE)
    if (!is.matrix(cd$weights))
        stop("colData(x)$weights must be a matrix column (cells x types)",
             call. = FALSE)
    if (need_purified && !"purified" %in% SummarizedExperiment::assayNames(x))
        stop("x has no 'purified' assay; rerun with splitParams(run = TRUE)",
             call. = FALSE)
    invisible(TRUE)
}

.needPkg <- function(pkg, why) {
    if (!requireNamespace(pkg, quietly = TRUE))
        stop("package '", pkg, "' is required to ", why,
             ". Install it and retry.", call. = FALSE)
    invisible(TRUE)
}

## spacexr exists in two mutually incompatible versions: the GitHub
## original (Reference/SpatialRNA/create.RCTD/run.RCTD) and the
## Bioconductor fork (createRctd/runRctd, taking SummarizedExperiments).
## Only the fork is supported, and the failure is worth naming precisely
## because the two share a package name.
.needSpacexrFork <- function() {
    .needPkg("spacexr", "fit RCTD")
    ex <- getNamespaceExports("spacexr")
    if (!all(c("createRctd", "runRctd") %in% ex))
        stop("the installed 'spacexr' does not export createRctd/runRctd. ",
             "This package targets the Bioconductor fork; the GitHub version ",
             "(dmcable/spacexr) uses create.RCTD/run.RCTD and a different ",
             "argument set.", call. = FALSE)
    invisible(TRUE)
}

## Coercion from a base matrix needs Matrix's coerce methods, which exist
## only once Matrix's namespace is loaded; importing them guarantees that.
#' @importClassesFrom Matrix CsparseMatrix dgCMatrix
#' @importMethodsFrom Matrix coerce
#' @noRd
.asDgC <- function(m) {
    if (methods::is(m, "dgCMatrix")) return(m)
    methods::as(methods::as(m, "CsparseMatrix"), "dgCMatrix")
}

## A result must survive saveRDS(). A section read from a store can hold
## its counts, and its coordinates, as Zarr-backed DelayedArrays (devel
## spatialdataR does); a result keeping them would point into the cache,
## and BiocGenerics' saveRDS() refuses it ("contains out-of-memory data").
## `an`/`counts` replace that assay with a copy already in memory; every
## other assay and reducedDim that is neither a base matrix nor a Matrix
## class is realised. Values are unchanged.
#' @noRd
.inMemory <- function(x, an = NULL, counts = NULL) {
    held <- function(m) is.matrix(m) || methods::is(m, "Matrix")
    if (!is.null(an)) SummarizedExperiment::assay(x, an, withDimnames = FALSE) <- counts
    for (a in SummarizedExperiment::assayNames(x)) {
        m <- SummarizedExperiment::assay(x, a, withDimnames = FALSE)
        if (!held(m))
            SummarizedExperiment::assay(x, a, withDimnames = FALSE) <- .asDgC(m)
    }
    if (methods::is(x, "SingleCellExperiment"))
        for (r in SingleCellExperiment::reducedDimNames(x)) {
            m <- SingleCellExperiment::reducedDim(x, r, withDimnames = FALSE)
            if (!held(m))
                SingleCellExperiment::reducedDim(x, r, withDimnames = FALSE) <- as.matrix(m)
        }
    x
}
