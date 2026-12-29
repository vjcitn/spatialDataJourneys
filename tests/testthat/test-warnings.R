test_that(".withWarnings records every warning, muffles it, keeps the value", {
    f <- function() { warning("first"); warning("second"); 42 }
    expect_silent(r <- .withWarnings(f()))
    expect_identical(r$value, 42)
    expect_length(r$warnings, 2L)
    expect_match(r$warnings[1], "^In f\\(\\): first$")
    expect_match(r$warnings[2], "second$")
})

test_that(".withWarnings grows past its initial buffer", {
    r <- .withWarnings({ for (i in 1:40) warning("w", i, call. = FALSE); "done" })
    expect_identical(r$value, "done")
    expect_identical(r$warnings, paste0("w", 1:40))
})

test_that(".withWarnings lets errors through", {
    expect_error(.withWarnings(stop("boom")), "boom")
})

test_that(".resignal gives one warning per distinct stage and message", {
    wf <- rbind(.warnFrame("runRctd", "t01", c("a", "b")),
                .warnFrame("runRctd", "t02", "a"),
                .warnFrame("SPLIT", NA_character_, "a"),
                .warnFrame("createRctd", "t03", character(0)))
    expect_identical(nrow(wf), 4L)
    w <- character(0)
    withCallingHandlers(.resignal(wf), warning = function(x) {
        w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
    })
    expect_length(w, 3L)
    expect_match(w[1], "^runRctd, 2 time\\(s\\) in 2 tile\\(s\\), first t01: a$")
    expect_match(w[2], "^runRctd, 1 time\\(s\\) in 1 tile\\(s\\), first t01: b$")
    expect_match(w[3], "^SPLIT, 1 time\\(s\\): a$")
    expect_silent(.resignal(.warnFrame("SPLIT", NA_character_, character(0))))
})

test_that(".resignal caps the number of distinct warnings shown", {
    wf <- .warnFrame("runRctd", "t01", paste0("m", 1:5))
    w <- character(0)
    withCallingHandlers(.resignal(wf, max_shown = 2L), warning = function(x) {
        w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
    })
    expect_length(w, 3L)
    expect_match(w[3], "^3 further distinct warning")
})
