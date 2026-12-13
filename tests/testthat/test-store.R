test_that("cachedZarrStore downloads once, unzips once, checks MD5", {
    skip_if_not_installed("BiocFileCache")
    td <- tempfile()
    dir.create(file.path(td, "TOY", "tables"), recursive = TRUE)
    writeLines("{}", file.path(td, "TOY", "zarr.json"))
    zf <- file.path(td, "TOY.zip")
    owd <- setwd(td)
    utils::zip(zf, "TOY", flags = "-rq")
    setwd(owd)
    bfc <- BiocFileCache::BiocFileCache(tempfile(), ask = FALSE)
    u <- paste0("file://", zf)

    p1 <- cachedZarrStore(u, md5 = unname(tools::md5sum(zf)), bfc = bfc)
    expect_identical(basename(p1), "TOY")
    expect_true(file.exists(file.path(p1, "zarr.json")))
    p2 <- cachedZarrStore(u, bfc = bfc)
    expect_identical(p2, p1)
    expect_identical(length(BiocFileCache::bfcinfo(bfc)$rid), 1L)

    expect_error(cachedZarrStore(u, md5 = "00", bfc = bfc, force = TRUE),
                 "MD5")
    expect_identical(length(BiocFileCache::bfcinfo(bfc)$rid), 0L)
    expect_false(dir.exists(dirname(p1)))
})
