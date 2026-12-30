## A section read from a store may hold its counts and coordinates as
## out-of-memory DelayedArrays (Zarr in devel spatialdataR). A result
## keeping them cannot be saved: BiocGenerics' saveRDS() refuses it. This
## failed a 66-minute Rep2 fit at its last line on 2026-12-30.
test_that(".inMemory() realises delayed assays and reducedDims, values unchanged", {
    skip_if_not(suppressWarnings(requireNamespace("HDF5Array", quietly = TRUE)), "HDF5Array not installed")   # quiet: an unrelated import notice in some libraries
    skip_if_not_installed("SingleCellExperiment")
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

test_that("punkstFit() returns its result in memory from an out-of-memory section", {
    skip_if_not_installed("arrow")
    skip_if_not(suppressWarnings(requireNamespace("HDF5Array", quietly = TRUE)), "HDF5Array not installed")   # quiet: an unrelated import notice in some libraries
    skip_if_not(.havePunkst(), "punkst binary not found (set PUNKST)")
    toy <- system.file("extdata", "toy", "punkst_toy", package = "spatialDataJourneys")
    x <- readRDS(file.path(toy, "section.rds"))
    h5 <- tempfile(fileext = ".h5")
    d <- x
    for (a in SummarizedExperiment::assayNames(d))
        SummarizedExperiment::assay(d, a, withDimnames = FALSE) <- HDF5Array::writeHDF5Array(
            .asDgC(SummarizedExperiment::assay(d, a, withDimnames = FALSE)), h5, a, as.sparse = TRUE)
    for (r in SingleCellExperiment::reducedDimNames(d))
        SingleCellExperiment::reducedDim(d, r, withDimnames = FALSE) <- HDF5Array::writeHDF5Array(
            as.matrix(SingleCellExperiment::reducedDim(d, r, withDimnames = FALSE)), h5, paste0("rd_", r))
    expect_true(BiocGenerics::containsOutOfMemoryData(d))

    cache <- tileCache(file.path(tempdir(), "punkst_oom_cache"))
    set.seed(3)
    y <- punkstFit(x, toy, punkstParams(n_topics = 3L), cache = cache, verbose = FALSE)
    set.seed(3)
    yd <- punkstFit(d, toy, punkstParams(n_topics = 3L), cache = cache, verbose = FALSE)
    expect_false(BiocGenerics::containsOutOfMemoryData(yd))
    expect_identical(yd$punkst_prob, y$punkst_prob)
    for (a in SummarizedExperiment::assayNames(y))
        expect_equal(as.matrix(SummarizedExperiment::assay(yd, a)),
                     as.matrix(SummarizedExperiment::assay(y, a)) + 0)
    f <- tempfile(fileext = ".rds")
    expect_silent(BiocGenerics::saveRDS(yd, f))
    expect_identical(ncol(readRDS(f)), ncol(y))
})
