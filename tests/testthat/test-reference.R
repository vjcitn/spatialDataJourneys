skip_if_not_installed("SummarizedExperiment")

mkref <- function(seed = 1, ngene = 40, ncell = 120, ntype = 4) {
    set.seed(seed)
    m <- matrix(rpois(ngene * ncell, 2), ngene, ncell,
                dimnames = list(paste0("g", seq_len(ngene)),
                                paste0("c", seq_len(ncell))))
    lab <- rep(paste0("T", seq_len(ntype)), length.out = ncell)
    list(m = m, lab = lab)
}

test_that("a reference without provenance cannot be built", {
    d <- mkref()
    expect_error(cellTypeReference(d$m, d$lab), "source")
})

test_that("drop_types removes cells before any count is taken", {
    d <- mkref()
    ref <- cellTypeReference(d$m, d$lab, source = "toy", drop_types = "T4")
    expect_equal(ncol(ref), sum(d$lab != "T4"))
    expect_false("T4" %in% levels(SummarizedExperiment::colData(ref)[[1]]))
    expect_match(paste(journey(ref)$detail, collapse = " "), "drop_types")
})

test_that("non-integer counts are accepted and recorded, negatives refused", {
    d <- mkref()
    ref <- cellTypeReference(d$m + 0.5, d$lab, source = "toy")
    expect_match(paste(journey(ref)$detail, collapse = " "), "integer")
    expect_error(cellTypeReference(d$m - 5, d$lab, source = "toy"), "negative")
})

test_that("referenceMeans orientation is explicit and rows sum to one", {
    d <- mkref()
    ref <- cellTypeReference(d$m, d$lab, source = "toy")
    tg <- referenceMeans(ref, orientation = "types_x_genes")
    gt <- referenceMeans(ref, orientation = "genes_x_types")
    expect_equal(dim(tg), rev(dim(gt)))
    expect_equal(unname(rowSums(tg)), rep(1, nrow(tg)), tolerance = 1e-12)
    expect_equal(tg, t(gt))
    expect_error(referenceMeans(ref, genes = "nope"), "absent")
})

test_that("validateReference catches a panel-restricted depth threshold", {
    d <- mkref(ncell = 200)
    ref <- cellTypeReference(d$m, d$lab, source = "toy")
    panel <- rownames(d$m)[1:6]           # a severe restriction
    expect_error(
        validateReference(ref, panel, rctd = rctdParams(ref_UMI_min = 100)),
        "ref_UMI_min")
    expect_silent(
        invisible(validateReference(ref, panel,
                                    rctd = rctdParams(ref_UMI_min = 0),
                                    error = FALSE)))
})

test_that("auditPanelCoverage orders the least supported type first", {
    d <- mkref()
    ref <- cellTypeReference(d$m, d$lab, source = "toy")
    a <- auditPanelCoverage(ref, rownames(d$m))
    expect_equal(nrow(a), 4L)
    expect_true(!is.unsorted(a$genes_specific))
    expect_true(all(a$depth_ratio <= 1 + 1e-9))
})
