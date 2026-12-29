## Reference downsampling: rctdParams(ref_n_cells_max, downsample).

test_that("rctdParams validates and records the downsampling choice", {
    p <- rctdParams()
    expect_identical(p$downsample, "per_tile")
    expect_identical(p$ref_n_cells_max, 10000L)
    expect_identical(rctdParams(downsample = "once")$downsample, "once")
    expect_error(rctdParams(downsample = "never"))
    expect_error(rctdParams(ref_n_cells_max = 0))
    expect_identical(rctdParams(ref_n_cells_max = 500)$ref_n_cells_max, 500L)
})

test_that("default downsampling leaves the RCTD cache key as before 0.0.23", {
    ## what rctdParams() built before ref_n_cells_max and downsample existed
    old <- function(UMI_min = NULL, UMI_min_sigma = NULL, ref_UMI_min = 25,
                    ref_n_cells_min = 10L, require_int = FALSE,
                    rctd_mode = "doublet", max_cores = 2L) {
        v <- list(UMI_min = UMI_min, UMI_min_sigma = UMI_min_sigma,
                  ref_UMI_min = ref_UMI_min, ref_n_cells_min = ref_n_cells_min,
                  require_int = require_int, rctd_mode = rctd_mode,
                  max_cores = max_cores)
        .mkParams(v, formals_defaults(old), "sdjRctdParams")
    }
    expect_identical(.rctdKeyParams(rctdParams()), old())
    expect_identical(.rctdKeyParams(rctdParams(ref_UMI_min = 10, max_cores = 4L)),
                     old(ref_UMI_min = 10, max_cores = 4L))
    expect_identical(.hashKey(.rctdKeyParams(rctdParams())), .hashKey(old()))
    ## a non-default choice gives a different key
    expect_false(identical(.hashKey(.rctdKeyParams(rctdParams(downsample = "once"))),
                           .hashKey(old())))
    expect_false(identical(.hashKey(.rctdKeyParams(rctdParams(ref_n_cells_max = 5L))),
                           .hashKey(old())))
})

test_that(".downsampleOnce filters by depth, then caps each type", {
    m <- Matrix::Matrix(1, 3, 10, sparse = TRUE,
                        dimnames = list(paste0("g", 1:3), paste0("r", 1:10)))
    m[, "r1"] <- 0                                   # fails ref_UMI_min = 2
    lab <- factor(c(rep("A", 7), rep("B", 3)))
    set.seed(1)
    ds <- .downsampleOnce(m, lab, ref_UMI_min = 2, n_max = 4L)
    expect_true(ds$sampled)
    expect_false("r1" %in% ds$cells)
    expect_identical(as.vector(table(lab[match(ds$cells, colnames(m))])),
                     c(4L, 3L))
    expect_true(all(c("r8", "r9", "r10") %in% ds$cells))
    set.seed(1)
    expect_identical(.downsampleOnce(m, lab, 2, 4L), ds)

    ## under the cap: every passing cell kept and no random number drawn
    set.seed(2); before <- .Random.seed
    ds2 <- .downsampleOnce(m, lab, ref_UMI_min = 2, n_max = 10L)
    expect_false(ds2$sampled)
    expect_identical(ds2$cells, paste0("r", 2:10))
    expect_identical(.Random.seed, before)
})
