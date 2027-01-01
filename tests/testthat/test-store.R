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

test_that(".cachedDownload caches a plain file and checks MD5 once", {
    skip_if_not_installed("BiocFileCache")
    f <- tempfile(fileext = ".rds")
    saveRDS(1:10, f)
    bfc <- BiocFileCache::BiocFileCache(tempfile(), ask = FALSE)
    u <- paste0("file://", f)

    p1 <- .cachedDownload(u, md5 = unname(tools::md5sum(f)), bfc = bfc,
                          force = FALSE)
    expect_identical(readRDS(p1), 1:10)
    expect_identical(.cachedDownload(u, md5 = NULL, bfc = bfc, force = FALSE),
                     p1)
    expect_error(.cachedDownload(u, md5 = "00", bfc = bfc, force = TRUE),
                 "MD5")
    expect_identical(length(BiocFileCache::bfcinfo(bfc)$rid), 0L)
})

test_that(".cachedDownload never caches an unverified download", {
    skip_if_not_installed("BiocFileCache")
    f <- tempfile(fileext = ".rds")
    saveRDS(letters, f)
    cdir <- tempfile()
    bfc <- BiocFileCache::BiocFileCache(cdir, ask = FALSE)
    u <- paste0("file://", f)
    before <- list.files(cdir)

    expect_error(.cachedDownload(u, md5 = "00", bfc = bfc, force = FALSE),
                 "nothing was cached")
    expect_identical(length(BiocFileCache::bfcinfo(bfc)$rid), 0L)
    expect_identical(list.files(cdir), before)

    ## an entry whose file has gone is downloaded again, not returned
    p <- .cachedDownload(u, md5 = NULL, bfc = bfc, force = FALSE)
    unlink(p)
    p2 <- .cachedDownload(u, md5 = unname(tools::md5sum(f)), bfc = bfc,
                          force = FALSE)
    expect_identical(readRDS(p2), letters)
    expect_identical(length(BiocFileCache::bfcinfo(bfc)$rid), 1L)
})

test_that(".cachedDownload finds an entry made by bfcadd(fpath = url)", {
    skip_if_not_installed("BiocFileCache")
    f <- tempfile(fileext = ".rds")
    saveRDS(1:3, f)
    bfc <- BiocFileCache::BiocFileCache(tempfile(), ask = FALSE)
    u <- paste0("file://", f)
    old <- unname(BiocFileCache::bfcadd(bfc, rname = basename(u), fpath = u,
                                        rtype = "web"))
    expect_identical(.cachedDownload(u, md5 = NULL, bfc = bfc, force = FALSE),
                     old)
})

test_that("resourceCached reports a cache hit, or says how to fill it", {
    skip_if_not_installed("BiocFileCache")
    bfc <- BiocFileCache::BiocFileCache(tempfile(), ask = FALSE)
    expect_message(hit <- resourceCached("wuReference", bfc = bfc),
                   "use wuReference\\(\\) to populate cache .* 0.4 GB\\.")
    expect_false(hit)
    expect_no_warning(suppressMessages(resourceCached("wuReference",
                                                      bfc = bfc)))
    ## an entry under the getter's URL is a hit, with no message
    f <- tempfile(fileext = ".rds")
    saveRDS(1, f)
    BiocFileCache::bfcadd(bfc, rname = .osnResource("wuReference")$url,
                          fpath = f, action = "copy")
    expect_silent(hit <- resourceCached("wuReference", bfc = bfc))
    expect_true(hit)
    expect_error(resourceCached("noSuchGetter"), "no OSN resource")
})

test_that("resourceCached never creates the default cache", {
    skip_if_not_installed("BiocFileCache")
    d <- tempfile()
    old <- BiocFileCache::getBFCOption("CACHE")
    BiocFileCache::setBFCOption("CACHE", d)
    on.exit(BiocFileCache::setBFCOption("CACHE", old))
    expect_false(suppressMessages(resourceCached("xenpancStore")))
    expect_false(dir.exists(d))
})

test_that("every OSN row is a getter or a listed result", {
    res <- listResults()
    getters <- setdiff(.osnResources$key, res$id)
    expect_true(all(vapply(getters, exists, NA,
                           envir = asNamespace("spatialDataJourneys"))))
    expect_true(all(res$id %in% .osnResources$key))
    expect_false(anyDuplicated(res$id) > 0L)
    expect_true(all(res$reference %in% listReferences()$name))
    expect_true(all(paste0(res$section, "Store") %in% .osnResources$key))
    al <- res$alias[!is.na(res$alias)]
    expect_true(all(vapply(al, exists, NA,
                           envir = asNamespace("spatialDataJourneys"))))
    expect_false(anyDuplicated(.osnResources$file) > 0L)
    expect_true(all(grepl("^[0-9a-f]{32}$", .osnResources$md5)))
})

test_that("fitResult resolves a result before any download", {
    expect_identical(.resultId("her2posRep2", "flex"), "her2posRep2_rctd_flex")
    expect_identical(.resultId("her2posRep2", "wu_minor", "rctdSplitTiled"),
                     "her2posRep2_rctd_wu_minor")
    expect_identical(.resultId("xenpanc"), "xenpanc_rctd_geosketch")
    expect_identical(.resultId("her2posRep2_rctd_wu"), "her2posRep2_rctd_wu")
    expect_error(.resultId("her2posRep2"), "several fitted results.*wu_minor")
    expect_error(.resultId("her2posRep2", "wu_5k"), "no fitted results")
    expect_error(.resultId("nosuch"), "no fitted result for section")
    expect_error(.resultId("xenpanc", method = "punkstFit"), "no fitted results")
})

test_that("resourceCached names the call that fills the cache", {
    skip_if_not_installed("BiocFileCache")
    bfc <- BiocFileCache::BiocFileCache(tempfile(), ask = FALSE)
    expect_message(expect_false(resourceCached("her2posRep2_rctd_wu", bfc)),
                   'fitResult\\("her2posRep2", "wu"\\) to populate')
    expect_message(resourceCached("xenpancResult", bfc), "use xenpancResult\\(\\)")
    expect_message(resourceCached("xenpanc_rctd_geosketch", bfc),
                   "use xenpancResult\\(\\)")
})
