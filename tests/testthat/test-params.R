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

test_that("the RCTD cache entry changes with every input of the fit", {
    key <- spatialDataJourneys:::.rctdKey
    cnt <- Matrix::sparseMatrix(i = c(1, 2, 3), j = c(1, 2, 3), x = c(4, 5, 6),
                                dims = c(3, 3),
                                dimnames = list(paste0("g", 1:3), paste0("c", 1:3)))
    xy <- cbind(x = 1:3, y = 3:1)
    ref <- cnt
    lab <- factor(c("A", "B", "A"))
    base <- key(cnt, xy, ref, lab, tileGrid(2L, 2L), rctdParams(), 10, 25)
    expect_match(base, "^rctd_[0-9a-f]{12}$")
    expect_identical(base,
                     key(cnt, xy, ref, lab, tileGrid(2L, 2L), rctdParams(), 10, 25))
    cnt2 <- cnt; cnt2[1, 1] <- 7
    lab2 <- factor(c("A", "B", "B"))
    variants <- c(
        key(cnt2, xy, ref, lab, tileGrid(2L, 2L), rctdParams(), 10, 25),
        key(cnt, xy + 1, ref, lab, tileGrid(2L, 2L), rctdParams(), 10, 25),
        key(cnt, xy, cnt2, lab, tileGrid(2L, 2L), rctdParams(), 10, 25),
        key(cnt, xy, ref, lab2, tileGrid(2L, 2L), rctdParams(), 10, 25),
        key(cnt, xy, ref, lab, tileGrid(3L, 2L), rctdParams(), 10, 25),
        key(cnt, xy, ref, lab, tileGrid(2L, 2L), rctdParams(ref_UMI_min = 50), 10, 25),
        key(cnt, xy, ref, lab, tileGrid(2L, 2L), rctdParams(), 11, 25))
    expect_false(any(variants == base))
    expect_identical(anyDuplicated(variants), 0L)
})

test_that("a cache written before keying is reported, not reused", {
    chk <- spatialDataJourneys:::.legacyCacheCheck
    d <- tempfile("sdjcache_")
    dir.create(file.path(d, "tiles"), recursive = TRUE)
    on.exit(unlink(d, recursive = TRUE))
    saveRDS(list(), file.path(d, "pooled.rds"))
    expect_warning(chk(tileCache(d), "rctd_000000000000"),
                   "move those files into")
    dir.create(file.path(d, "rctd_000000000000"))
    expect_silent(chk(tileCache(d), "rctd_000000000000"))
    unlink(file.path(d, c("tiles", "pooled.rds")), recursive = TRUE)
    expect_silent(chk(tileCache(d), "rctd_111111111111"))
})
