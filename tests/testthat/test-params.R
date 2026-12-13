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

test_that(".weightsOffOne ignores rounding and flags real departures", {
    w <- rbind(c(0.1, 0.2, 0.7), c(1/3, 1/3, 1/3), c(0.5, 0.5, 0))
    expect_equal(spatialDataJourneys:::.weightsOffOne(w)$n, 0L)
    w2 <- rbind(w, c(0, 0, 0), c(0.5, 0.4, 0))
    off <- spatialDataJourneys:::.weightsOffOne(w2)
    expect_equal(off$n, 2L)
    expect_equal(off$max, 1)
    expect_equal(spatialDataJourneys:::.weightsOffOne(rbind(c(NaN, 1)))$n, 1L)
})

test_that("splitParams accepts RCTD's spot classes and refuses typos", {
    sp <- splitParams(cell_classes = c("singlet", "doublet_certain",
                                       "doublet_uncertain"))
    expect_equal(sp$cell_classes,
                 c("singlet", "doublet_certain", "doublet_uncertain"))
    expect_null(splitParams(cell_classes = NULL)$cell_classes)
    expect_error(splitParams(cell_classes = c("singlet", "doublet_certian")),
                 "doublet_certian")
})

test_that(".hashKey is stable and content-sensitive", {
    k <- spatialDataJourneys:::.hashKey
    a <- list(m = matrix(1:6, 2), cls = c("singlet", "doublet_certain"))
    expect_identical(k(a), k(a))
    expect_match(k(a), "^[0-9a-f]{12}$")
    b <- a; b$cls <- c(b$cls, "doublet_uncertain")
    expect_false(identical(k(a), k(b)))
})

test_that("saved random number state restores the stream exactly", {
    get <- spatialDataJourneys:::.rngGet
    put <- spatialDataJourneys:::.rngPut
    old <- get()
    on.exit(put(old))
    set.seed(1); runif(5)
    s <- get(); want <- runif(3)
    set.seed(99); runif(10)              # the stream moves on, e.g. a new session
    put(s)
    expect_identical(runif(3), want)
    put(NULL)
    expect_null(get())
})
