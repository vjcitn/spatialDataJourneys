test_that(".centralCells picks a square around the median", {
    xy <- as.matrix(expand.grid(x = 1:21, y = 1:21))
    ix <- .centralCells(xy, 9)
    expect_length(ix, 9)
    expect_equal(sort(unique(xy[ix, "x"])), 10:12)
    expect_equal(sort(unique(xy[ix, "y"])), 10:12)
    expect_identical(ix, sort(ix))
    expect_length(.centralCells(xy, 1e6), nrow(xy))
})

test_that(".treeMemory reads this process", {
    skip_if_not_installed("ps")
    m <- .treeMemory(ps::ps_handle())
    expect_named(m, c("rss_mb", "procs", "swap_mb"))
    expect_gt(m[["rss_mb"]], 10)
    expect_gte(m[["procs"]], 1)
})

test_that(".peak tolerates empty and missing samples", {
    expect_identical(.peak(numeric(0)), NA_real_)
    expect_identical(.peak(c(NA_real_, NA_real_)), NA_real_)
    expect_identical(.peak(c(1, NA, 3)), 3)
})

test_that("rctdTiming rejects bad cores before starting anything", {
    skip_if_not_installed("callr")
    skip_if_not_installed("ps")
    skip_if_not(requireNamespace("spacexr", quietly = TRUE) &&
                "runRctd" %in% getNamespaceExports("spacexr"))
    x <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, 2, 2, dimnames = list(c("a", "b"), c("c1", "c2")))),
        reducedDims = list(spatial = cbind(x = 1:2, y = 1:2)))
    expect_error(rctdTiming(x, NULL, cores = 0), "positive integers")
})
