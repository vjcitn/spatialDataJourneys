toyDir <- function()
    system.file("extdata", "toy", "punkst_toy", package = "spatialDataJourneys")

withEnv <- function(value, code) {
    old <- Sys.getenv("PUNKST", NA)
    on.exit(if (is.na(old)) Sys.unsetenv("PUNKST") else
        Sys.setenv(PUNKST = old))
    Sys.setenv(PUNKST = value)
    force(code)
}

test_that("punkstParams validates and records defaults", {
    p <- punkstParams()
    expect_s3_class(p, "sdjPunkstParams")
    expect_identical(p$n_topics, 12L)
    ## no seed argument: the seed is drawn from R's stream by punkstFit()
    expect_false(any(c("seed", "model_threads") %in% names(p)))
    expect_error(punkstParams(seed = 7), "unused argument")
    expect_identical(.fmtParams(p), "all defaults")
    expect_identical(.fmtParams(punkstParams(n_topics = 3)), "n_topics=3")
    expect_identical(punkstParams(n_topics = 3L)$top_k, 3L)  # capped at K
    expect_error(punkstParams(n_topics = 1L), "n_topics")
    expect_error(punkstParams(n_topics = 2.5), "n_topics")
    expect_error(punkstParams(hex_grid_dist = 0), "hex_grid_dist")
    expect_error(punkstParams(min_qv = -1), "min_qv")
})

test_that(".needPunkst reads PUNKST and fails clearly", {
    withEnv(file.path(tempdir(), "no_such_punkst"), {
        expect_error(.needPunkst(), "not an executable")
        expect_false(.havePunkst())
    })
    withEnv(tempdir(), expect_error(.needPunkst(), "not an executable"))
})

test_that(".transcriptsPath finds the points element", {
    p <- .transcriptsPath(toyDir())
    expect_true(endsWith(p, file.path("transcripts", "points.parquet")))
    expect_error(.transcriptsPath(toyDir(), "nope"), "points/nope")
    expect_error(.transcriptsPath(file.path(tempdir(), "absent")), "store")
})

test_that(".punkstReadCells reads both annotate-cell layouts", {
    f <- tempfile(fileext = ".tsv")
    writeLines(c("#CellID\tnQuery\tK1\tP1\tK2\tP2",
                 "0\t10\t1\t0.5\t0\t0.5",
                 "2\t20\t1\t0.6\t0\t0.2",
                 "1\t5\t0\t1\t1\t0"), f)
    r <- .punkstReadCells(f, 3L)
    expect_identical(r$cell, c(2L, 1L))
    expect_identical(r$n, c(20L, 5L))
    expect_equal(r$P[1, ], c(0.25, 0.75, 0))   # renormalised over top-k
    expect_equal(rowSums(r$P), c(1, 1))
    writeLines(c("#CellID\tCellComp\tnQuery\tK1\tP1",
                 "3\tALL\t9\t2\t1", "3\t0\t4\t2\t1", "3\t1\t5\t2\t1"), f)
    r <- .punkstReadCells(f, 3L)
    expect_identical(r$cell, 3L)
    expect_identical(r$n, 9L)
    expect_equal(r$P[1, ], c(0, 0, 1))
})

test_that(".punkstExport maps cells and filters genes and qv", {
    skip_if_not_installed("arrow")
    x <- readRDS(file.path(toyDir(), "section.rds"))
    out <- tempfile(fileext = ".tsv")
    n <- .punkstExport(.transcriptsPath(toyDir()), x, 20, 50, out, FALSE)
    expect_identical(n[["read"]], 59383)
    expect_identical(n[["written"]], 59383)
    expect_identical(n[["in_cells"]], sum(SummarizedExperiment::assay(x, "X")))
    d <- utils::read.delim(out, check.names = FALSE)
    expect_identical(names(d), c("#x", "y", "feature", "count", "cell",
                                 "nucleus"))
    expect_identical(nrow(d), 59383L)
    expect_true(all(d$cell >= 0 & d$cell <= ncol(x)))
    ## per-cell totals agree with the section's counts
    tot <- tabulate(d$cell[d$cell > 0], ncol(x))
    expect_equal(tot, unname(Matrix::colSums(SummarizedExperiment::assay(x, "X"))))
    ## dropping genes from x drops their transcripts; qv filters all here
    n2 <- .punkstExport(.transcriptsPath(toyDir()), x[1:30, ], 20, 50,
                        tempfile(), FALSE)
    expect_identical(n2[["offpanel"]] + n2[["written"]], 59383)
    expect_lt(n2[["written"]], 59383)
    expect_error(.punkstExport(.transcriptsPath(toyDir()), x, 50, 50,
                               tempfile(), FALSE), "no transcripts")
})

test_that("punkstFit recovers the simulated types (needs the binary)", {
    skip_if_not_installed("arrow")
    skip_if_not(.havePunkst(), "punkst binary not found (set PUNKST)")
    x <- readRDS(file.path(toyDir(), "section.rds"))
    cache <- tileCache(file.path(tempdir(), "punkst_test_cache"))
    set.seed(3)
    y <- punkstFit(x, toyDir(), punkstParams(n_topics = 3L), cache = cache,
                   verbose = FALSE)
    expect_s4_class(y, "SingleCellExperiment")
    expect_identical(ncol(y), ncol(x))
    P <- y$punkst_prob
    expect_identical(dim(P), c(ncol(x), 3L))
    expect_equal(unname(rowSums(P)), rep(1, ncol(x)), tolerance = 1e-8)
    ## each factor is one simulated type, per cell, including off-band cells
    tab <- table(y$truth, y$punkst_top)
    lab <- rownames(tab)[apply(tab, 2, which.max)]
    expect_setequal(lab, c("A", "B", "C"))
    call <- lab[as.integer(y$punkst_top)]
    expect_gte(mean(call == y$truth), 0.95)
    off <- y$truth != y$domain
    expect_gte(mean(call[off] == y$truth[off]), 0.9)
    m <- S4Vectors::metadata(y)$punkst
    expect_identical(dim(m$model), c(60L, 3L))
    expect_true(is.integer(m$seed))
    expect_true(m$seed >= 1L && m$seed <= 1e9)
    j <- S4Vectors::metadata(y)$journey
    expect_identical(nrow(j), 1L)
    expect_match(j$detail, "decode=single_molecule")
    ## the same R seed resumes every stage and returns the same values
    set.seed(3)
    y2 <- punkstFit(x, toyDir(), punkstParams(n_topics = 3L), cache = cache,
                    verbose = FALSE)
    expect_identical(y2$punkst_prob, y$punkst_prob)
    ## with --reproducible-init the model does not depend on threads:
    ## fresh caches at 1 and 4 threads, same R seed
    c1 <- tileCache(file.path(tempdir(), "punkst_thr1"))
    c4 <- tileCache(file.path(tempdir(), "punkst_thr4"))
    set.seed(3)
    z1 <- punkstFit(x, toyDir(), punkstParams(n_topics = 3L, threads = 1L),
                    cache = c1, verbose = FALSE)
    set.seed(3)
    z4 <- punkstFit(x, toyDir(), punkstParams(n_topics = 3L, threads = 4L),
                    cache = c4, verbose = FALSE)
    expect_identical(S4Vectors::metadata(z1)$punkst$model,
                     S4Vectors::metadata(z4)$punkst$model)
    expect_identical(z1$punkst_top, z4$punkst_top)
    expect_equal(z1$punkst_prob, z4$punkst_prob, tolerance = 1e-6)
    unlink(c(c1$dir, c4$dir), recursive = TRUE)
    expect_error(punkstFit(y, toyDir(), punkstParams(n_topics = 3L),
                           cache = cache, verbose = FALSE), "prefix")
    unlink(cache$dir, recursive = TRUE)
})
