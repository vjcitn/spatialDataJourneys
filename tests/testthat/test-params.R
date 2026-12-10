test_that("captured defaults align with formals, NULLs included", {
    for (p in list(rctdParams(), splitParams(), tileCache())) {
        d <- attr(p, "defaults")
        expect_identical(names(p), names(d))
        for (k in names(p)) expect_identical(p[[k]], d[[k]])
    }
})

test_that("the journey records only what differs from the default", {
    expect_equal(spatialDataJourneys:::.fmtParams(rctdParams()), "all defaults")
    expect_equal(spatialDataJourneys:::.fmtParams(rctdParams(max_cores = 8L)),
                 "max_cores=8")
    expect_equal(
        spatialDataJourneys:::.fmtParams(
            splitParams(remove_residual_contamination = FALSE)),
        "remove_residual_contamination=FALSE")
})

test_that("the two defaults that were learned the hard way are the defaults", {
    p <- rctdParams()
    expect_false(p$require_int)   # multi-platform references are non-integer
    expect_equal(p$max_cores, 2L) # memory scales with cells per fork
    expect_true(splitParams()$remove_residual_contamination)
})
