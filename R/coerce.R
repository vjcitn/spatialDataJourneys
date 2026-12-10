## ---------------------------------------------------------------------
## SpatialData -> SpatialExperiment.
##
## The coordinate space is the whole difficulty, so it is an argument with
## a default and a warning rather than an internal detail.
## ---------------------------------------------------------------------

#' Read a SpatialData store as a SpatialExperiment
#'
#' Pulls the table and its cell coordinates out of an OME-Zarr
#' \pkg{spatialdata} store and returns the \linkS4class{SpatialExperiment}
#' that the fitting code consumes, dropping negative-control features and
#' recording what was dropped.
#'
#' \strong{Coordinate space.} A Xenium store's cell coordinates are already
#' in microns in their intrinsic space; the single scale transformation to
#' the \code{"global"} space is 4.706, which is \code{1 / 0.2125}, the
#' reciprocal of the pixel size -- so \code{"global"} is image pixels, not
#' physical units. Applying the transformation therefore converts correct
#' micron coordinates into pixel coordinates, which silently rescales every
#' distance the fit depends on. \code{space = "intrinsic"} leaves them
#' alone and is the default; \code{"global"} warns. Note that
#' \code{CTunit()} is not a reliable guide here, since it returns the NGFF
#' placeholder \code{"unit"}.
#'
#' @param sdata a \code{SpatialData} object, or a path to a Zarr store.
#' @param table which table element to use, by name or index.
#' @param space coordinate space. Only \code{"intrinsic"} is applied;
#'   \code{"global"} is refused with an explanation rather than silently
#'   rescaling.
#' @param drop_controls drop features matching \code{control_pattern}. They
#'   belong in \code{\link{panelQC}}, not in a deconvolution fit.
#' @param control_pattern regular expression identifying control features.
#' @param dimred name of the \code{reducedDim} holding cell coordinates.
#' @param verbose report what was found.
#' @param ... passed to \code{readSpatialData} when \code{sdata} is a path;
#'   images, labels and shapes are not read by default since only the table
#'   is needed.
#' @return A \linkS4class{SpatialExperiment} with a \code{counts} assay,
#'   \code{spatialCoords}, and a journey.
#' @export
asSpatialExperiment <- function(sdata, table = 1L,
                                space = c("intrinsic", "global"),
                                drop_controls = TRUE,
                                control_pattern =
                                    "^(NegControl|Unassigned|BLANK|antisense)",
                                dimred = "spatial", verbose = TRUE, ...) {
    space <- match.arg(space)
    .needPkg("spatialdataR", "read a SpatialData store")
    if (is.character(sdata) && length(sdata) == 1L) {
        .say(verbose, "reading store %s", sdata)
        sdata <- spatialdataR::readSpatialData(
            sdata, images = FALSE, labels = FALSE, shapes = FALSE, ...)
    }
    sce <- spatialdataR::table(sdata, table)
    ## A table read from a Zarr store commonly arrives with its single
    ## assay unnamed, which every downstream assay("counts") call then
    ## fails on. Name the first assay and leave any others alone.
    an <- SummarizedExperiment::assayNames(sce)
    if (!length(an) || all(is.na(an)))
        stop("the table element has no assays", call. = FALSE)
    if (!"counts" %in% an) {
        an[1] <- "counts"
        SummarizedExperiment::assayNames(sce) <- an
        .say(verbose, "named the first assay 'counts'")
    }
    rd <- SingleCellExperiment::reducedDimNames(sce)
    .say(verbose, "reducedDims: %s", paste(rd, collapse = ", "))
    if (!dimred %in% rd)
        stop("no reducedDim named '", dimred, "'; available: ",
             paste(rd, collapse = ", "), call. = FALSE)

    xy <- as.matrix(SingleCellExperiment::reducedDim(sce, dimred))[, 1:2,
                                                                   drop = FALSE]
    colnames(xy) <- c("x", "y")
    rownames(xy) <- colnames(sce)

    if (space == "global") {
        ## Refused rather than warned about. A warning that does not change
        ## behaviour is worse than an error: it implies the transformation
        ## was applied when it was not. Anyone who genuinely wants pixels
        ## can scale explicitly, having read why they probably do not.
        stop("space='global' is not applied by this function. For a Xenium ",
             "store the transformation to 'global' is a scale of 1/0.2125 ",
             "= 4.706, so 'global' is image pixels while the intrinsic ",
             "coordinates are already microns: transforming would rescale ",
             "every distance the fit depends on. If pixels are really ",
             "wanted, multiply spatialCoords() yourself.", call. = FALSE)
    }

    m <- .asDgC(SummarizedExperiment::assay(sce, "counts"))
    ctrl <- grep(control_pattern, rownames(m), value = TRUE)
    if (drop_controls && length(ctrl))
        m <- m[setdiff(rownames(m), ctrl), , drop = FALSE]
    rm(sce); gc()

    dep <- Matrix::colSums(m)
    out <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = m),
        colData = S4Vectors::DataFrame(row.names = colnames(m)),
        spatialCoords = xy)
    .step(out, "asSpatialExperiment", c(
        sprintf("space=%s", space),
        sprintf("%d genes x %d cells", nrow(m), ncol(m)),
        sprintf("%d control features %s", length(ctrl),
                if (drop_controls) "dropped" else "retained"),
        sprintf("depth median %.0f, q02 %.0f", stats::median(dep),
                stats::quantile(dep, 0.02)),
        sprintf("extent x %.0f-%.0f, y %.0f-%.0f", min(xy[, 1]), max(xy[, 1]),
                min(xy[, 2]), max(xy[, 2]))))
}
