## A section read from a store may hold its counts and coordinates as
## out-of-memory DelayedArrays (Zarr in devel spatialdataR). A result
## keeping them cannot be saved: BiocGenerics' saveRDS() refuses it. This
## failed a 66-minute Rep2 fit at its last line on 2026-12-30.
test_that(".inMemory() realises delayed assays and reducedDims, values unchanged", {
    skip_if_not_installed("HDF5Array")
    skip_if_not_installed("SingleCellExperiment")
    suppressWarnings(loadNamespace("HDF5Array"))   # an unrelated import notice in some libraries
    set.seed(3)
    cm <- matrix(rpois(40 * 25, 2), 40, dimnames = list(paste0("g", 1:40), paste0("c", 1:25)))
    xy <- cbind(x = runif(25), y = runif(25))
    h5 <- tempfile(fileext = ".h5")
    x <- SingleCellExperiment::SingleCellExperiment(
        list(X = HDF5Array::writeHDF5Array(methods::as(cm, "dgCMatrix"), h5, "X", as.sparse = TRUE),
             other = HDF5Array::writeHDF5Array(cm, h5, "other")),
        reducedDims = list(spatial = HDF5Array::writeHDF5Array(xy, h5, "xy")))
    expect_true(BiocGenerics::containsOutOfMemoryData(x))
    expect_error(BiocGenerics::saveRDS(x, tempfile()), "out-of-memory")

    s <- x[1:30, 3:20]
    y <- .inMemory(s, "X", .asDgC(SummarizedExperiment::assay(s, "X")))
    expect_false(BiocGenerics::containsOutOfMemoryData(y))
    expect_s4_class(SummarizedExperiment::assay(y, "X"), "dgCMatrix")
    expect_s4_class(SummarizedExperiment::assay(y, "other"), "dgCMatrix")
    expect_true(is.matrix(SingleCellExperiment::reducedDim(y, "spatial")))
    expect_equal(as.matrix(SummarizedExperiment::assay(y, "X")), cm[1:30, 3:20] + 0)
    expect_equal(as.matrix(SummarizedExperiment::assay(y, "other")), cm[1:30, 3:20] + 0)
    expect_equal(unname(SingleCellExperiment::reducedDim(y, "spatial")), unname(xy[3:20, ]))
    expect_identical(dimnames(y), dimnames(s))
    f <- tempfile(fileext = ".rds")
    expect_silent(BiocGenerics::saveRDS(y, f))
    expect_equal(dim(readRDS(f)), c(30L, 18L))

    ## already in memory: returned unchanged
    z <- .inMemory(y)
    expect_identical(z, y)
})
