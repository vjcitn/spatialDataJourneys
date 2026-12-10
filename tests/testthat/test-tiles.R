test_that("every tiling is a partition: no cell lost, none duplicated", {
    set.seed(1)
    n <- 4000
    xy <- cbind(x = c(runif(2800, 0, 5000), runif(1200, 5000, 11000)),
                y = runif(n, 0, 5800))
    for (spec in list(tileGrid(6L, 4L),
                      tileGrid(6L, 4L, balance = "area"),
                      tileSize(2000),
                      tilePartition(rep(c("a", "b", "c"), length.out = n)))) {
        tl <- makeTiles(xy, spec)
        expect_equal(sum(lengths(tl)), n)
        expect_false(anyDuplicated(unlist(tl)) > 0)
        expect_true(all(lengths(tl) > 0))
    }
})

test_that("cell-balanced tiles are equal in count, area-balanced are not", {
    set.seed(2)
    n <- 4000
    xy <- cbind(x = c(runif(2800, 0, 5000), runif(1200, 5000, 11000)),
                y = runif(n, 0, 5800))
    gc_ <- makeTiles(xy, tileGrid(6L, 4L, balance = "cells"))
    ga <- makeTiles(xy, tileGrid(6L, 4L, balance = "area"))
    expect_lt(max(lengths(gc_)) / min(lengths(gc_)), 1.1)
    expect_gt(max(lengths(ga)) / min(lengths(ga)), 1.5)
})

test_that("a mismatched partition is refused rather than recycled", {
    xy <- cbind(x = 1:10, y = 1:10)
    expect_error(makeTiles(xy, tilePartition(rep("a", 3))), "length")
    expect_error(makeTiles(xy, list(kind = "grid")), "tileGrid")
})
