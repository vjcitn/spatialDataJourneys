#' Retrieve, cache and unzip a zipped SpatialData Zarr store
#'
#' Downloads a zip archive of a Zarr store into a BiocFileCache (once),
#' unzips it beside the cached archive on first use, and returns the path
#' of the store, ready for `spatialdataR::readSpatialData()`. Later calls
#' find both the archive and the unzipped store and do no network or disk
#' work beyond checking that they exist.
#'
#' The store is the directory holding `zarr.json`: either the top of the
#' archive or its single top-level directory (as when `XZARR/` itself was
#' zipped).
#'
#' @param url character(1), the URL of the zip archive.
#' @param md5 optional character(1), the archive's expected MD5. Checked
#'   after download; a download is added to the cache only when complete
#'   and matching, so an interrupted or corrupt one is never reused.
#' @param bfc a `BiocFileCache`; the default is the user's default cache.
#' @param force logical(1); `TRUE` re-downloads and re-unzips.
#' @return character(1), the path of the unzipped store.
#' @seealso `inst/scripts/make-XZARR.md` for the provenance of the store
#'   used in the `xenpanc` vignette.
#' @examples
#' ## the store behind xenpancStore()
#' if (resourceCached("xenpancStore")) {
#'     path <- cachedZarrStore(paste0("https://mghp.osn.xsede.org/",
#'         "bir190004-bucket01/BiocXenZarr/xen2panc.zarr.zip"),
#'         md5 = "8f6f8eeb0a3b30a26c97feffba008199")
#'     print(list.files(path))
#' }
#' @export
cachedZarrStore <- function(url, md5 = NULL, bfc = NULL, force = FALSE) {
    stopifnot(is.character(url), length(url) == 1L, !is.na(url),
              is.null(md5) || (is.character(md5) && length(md5) == 1L),
              is.logical(force), length(force) == 1L)
    .needPkg("BiocFileCache", "cache the downloaded store")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)

    if (force) {
        hit <- BiocFileCache::bfcquery(bfc, url, field = c("rname", "fpath"),
                                       exact = TRUE)
        if (nrow(hit))
            unlink(.unzipDir(BiocFileCache::bfcrpath(bfc, rids = hit$rid[1L])),
                   recursive = TRUE)
    }
    zip <- .cachedDownload(url, md5 = md5, bfc = bfc, force = force)
    exdir <- .unzipDir(zip)
    if (!dir.exists(exdir)) .unzipStore(zip, exdir)
    .findStore(exdir)
}

## Path of `url` in `bfc`, downloading it if absent (or if `force`).
##
## The download goes to a temporary file in the cache directory and is
## registered only once complete and, given `md5`, verified; so an
## interrupted or corrupt download never becomes a cache entry that later
## calls would return unchecked. Entries are found by URL, as `rname` or
## `fpath`, which also finds entries added by `bfcadd(fpath = url)`.
.cachedDownload <- function(url, md5, bfc, force) {
    hit <- BiocFileCache::bfcquery(bfc, url, field = c("rname", "fpath"),
                                   exact = TRUE)
    if (nrow(hit)) {
        path <- unname(BiocFileCache::bfcrpath(bfc, rids = hit$rid[1L]))
        if (!force && file.exists(path)) return(path)
        unlink(path)
        BiocFileCache::bfcremove(bfc, hit$rid)
    }

    tmp <- tempfile("download_", tmpdir = BiocFileCache::bfccache(bfc))
    on.exit(unlink(tmp))
    op <- options(timeout = max(3600, getOption("timeout")))
    status <- utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
    options(op)
    if (status != 0L || !file.exists(tmp))
        stop("download of ", url, " failed", call. = FALSE)
    if (!is.null(md5)) {
        got <- unname(tools::md5sum(tmp))
        if (!identical(tolower(got), tolower(md5)))
            stop("MD5 of the download is ", got, ", expected ", md5,
                 "; nothing was cached.", call. = FALSE)
    }

    path <- BiocFileCache::bfcnew(bfc, rname = url,
                                  ext = paste0("_", basename(url)))
    if (!file.rename(tmp, path)) {
        BiocFileCache::bfcremove(bfc, names(path))
        stop("could not move the download into the cache", call. = FALSE)
    }
    unname(path)
}

## The unzipped store lives beside its archive in the cache directory, so
## removing the cache directory removes both.
.unzipDir <- function(zip) paste0(zip, "_unzipped")

## Unzip into a sibling temporary directory and rename it into place, so an
## interrupted unzip never leaves a directory that looks complete.
.unzipStore <- function(zip, exdir) {
    tmp <- paste0(exdir, ".partial")
    unlink(tmp, recursive = TRUE)
    utils::unzip(zip, exdir = tmp)
    if (!file.rename(tmp, exdir)) {
        unlink(tmp, recursive = TRUE)
        stop("could not move the unzipped store to ", exdir, call. = FALSE)
    }
    invisible(exdir)
}

.findStore <- function(exdir) {
    if (file.exists(file.path(exdir, "zarr.json")) ||
        file.exists(file.path(exdir, ".zgroup")))
        return(exdir)
    sub <- list.dirs(exdir, recursive = FALSE)
    sub <- sub[!basename(sub) %in% "__MACOSX"]
    ok <- file.exists(file.path(sub, "zarr.json")) |
          file.exists(file.path(sub, ".zgroup"))
    if (sum(ok) != 1L)
        stop("no single Zarr store (a directory with zarr.json or .zgroup) ",
             "at the top of ", exdir, call. = FALSE)
    sub[ok]
}

## The files on OSN that the package downloads: one row per file. `key` is
## the getter's name for a store or reference, and for a fitted result its
## `id` in inst/extdata/results.csv (fitResult()). `mb` is the download
## size, quoted by resourceCached(); `zip` marks a zipped store, unzipped
## by cachedZarrStore(). Add a row with each new getter or result.
.osnResources <- data.frame(
    key = c("xenpancStore", "her2posStore", "her2posRep2Store",
               "xzbreast5kStore", "xenpancReference", "xenpanc_rctd_geosketch",
               "xzbreast5kReference", "her2posFlexReference", "wuReference",
               "xzbreast5k_rctd_wu5k", "her2posRep2_rctd_flex",
               "her2posRep2_rctd_wu", "her2posRep2_rctd_wu_minor"),
    file = c("xen2panc.zarr.zip", "her2posbrcaXZarr.zip",
             "her2posRep2.zarr.zip", "xzbr5k.zip",
             "FullAtlas_3k_Geosketch.rds", "xenpanc_result_0.0.4.rds",
             "ref_wu_5k.rds", "ref_her2pos_flex.rds",
             "ref_wu_major_minor.rds", "xzbreast5k_wu_major_0.0.20.rds",
             "her2posRep2_flex_0.0.34.rds", "her2posRep2_wu_0.0.34.rds",
             "her2posRep2_wu_minor_0.0.34.rds"),
    md5 = c("8f6f8eeb0a3b30a26c97feffba008199",
            "ec78ac4ebcbf8afb837767300229130a",
            "1b173f8cceb443d4abaefdb997a1090a",
            "a8214593fb2c7e6ac8b5d7ff77cd308b",
            "c52879f2f65eadd0b476116218dc9d49",
            "13a0a7ae9d8eeb83400c1212b36d4202",
            "da0945b0172e76621c6d426f70f55b09",
            "6104e6c400b755051c4533836bd5ae76",
            "fa465d2fcfd19a075bd8121f82561164",
            "8361a4acfc9738c6e0f9a6a364fd78cc",
            "b85c3e277cec7f40174fc3604d4b9282",
            "75fd7d2f255601f9ecf36f217811c536",
            "541bb4a736acecefb2f3000daaffbb0b"),
    mb = c(2048, 3731, 3316, 2178, 262, 54, 84, 182, 405, 206, 52, 52, 67),
    zip = c(TRUE, TRUE, TRUE, TRUE, rep(FALSE, 9)),
    stringsAsFactors = FALSE)
.osnBase <- "https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/"

.osnResource <- function(key) {
    stopifnot(is.character(key), length(key) == 1L)
    i <- match(key, .osnResources$key)
    if (is.na(i))
        stop("no OSN resource ", sQuote(key), "; known: ",
             paste(.osnResources$key, collapse = ", "), call. = FALSE)
    r <- as.list(.osnResources[i, ])
    r$url <- paste0(.osnBase, r$file)
    r
}

## The body of every getter, and of fitResult().
.osnGet <- function(key, bfc, force) {
    stopifnot(is.logical(force), length(force) == 1L)
    r <- .osnResource(key)
    if (r$zip)
        return(cachedZarrStore(r$url, md5 = r$md5, bfc = bfc, force = force))
    .needPkg("BiocFileCache", "cache the downloaded file")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    .cachedDownload(r$url, md5 = r$md5, bfc = bfc, force = force)
}

#' Is a getter's download already in the cache?
#'
#' For examples and vignettes that need one of the large files on the Open
#' Storage Network. `resourceCached("wuReference")` returns `TRUE` when the
#' file [wuReference()] returns is already in the BiocFileCache, so the
#' getter will not download. Otherwise it returns `FALSE` with a message,
#' not a warning, naming the call that fills the cache and the size of the
#' download. Wrap the example in `if (resourceCached(...)) { }`: where the
#' cache is empty, it then does nothing but say how to fill it.
#'
#' It never downloads, and never creates a cache: when `bfc` is `NULL` and
#' the default BiocFileCache does not exist yet, the answer is `FALSE`.
#' A cached zip that is not yet unzipped counts as cached, since the getter
#' then needs no download.
#'
#' @param getter character(1), the name of a getter: `"xenpancStore"`,
#'   `"her2posStore"`, `"her2posRep2Store"`, `"xzbreast5kStore"`,
#'   `"xenpancReference"`, `"xenpancResult"`, `"xzbreast5kReference"`,
#'   `"her2posFlexReference"`, `"wuReference"` or `"xzbreast5kResult"`;
#'   or the `id` of a fitted result in [listResults()], such as
#'   `"her2posRep2_rctd_flex"`, which [fitResult()] returns.
#' @inheritParams cachedZarrStore
#' @return logical(1).
#' @examples
#' resourceCached("wuReference")
#' ## in an empty cache, only the message
#' resourceCached("wuReference",
#'     bfc = if (requireNamespace("BiocFileCache", quietly = TRUE))
#'         BiocFileCache::BiocFileCache(tempfile(), ask = FALSE))
#' @export
resourceCached <- function(getter, bfc = NULL) {
    stopifnot(is.character(getter), length(getter) == 1L)
    res <- listResults()
    i <- match(getter, res$alias)
    key <- if (is.na(i)) getter else res$id[i]
    j <- match(key, res$id)
    call <- if (is.na(j)) paste0(getter, "()")
    else if (!is.na(res$alias[j])) paste0(res$alias[j], "()")
    else sprintf('fitResult("%s", "%s")', res$section[j], res$reference[j])
    r <- .osnResource(key)
    hit <- FALSE
    if (requireNamespace("BiocFileCache", quietly = TRUE)) {
        if (is.null(bfc)) {
            dir <- BiocFileCache::getBFCOption("CACHE")
            if (file.exists(file.path(dir, "BiocFileCache.sqlite")))
                bfc <- BiocFileCache::BiocFileCache(dir, ask = FALSE)
        }
        if (!is.null(bfc)) {
            q <- BiocFileCache::bfcquery(bfc, r$url,
                                         field = c("rname", "fpath"),
                                         exact = TRUE)
            hit <- nrow(q) > 0L &&
                file.exists(BiocFileCache::bfcrpath(bfc, rids = q$rid[1L]))
        }
    }
    if (!hit)
        message("use ", call, " to populate cache before running this ",
                "example; download will be ", signif(r$mb / 1000, 2), " GB.")
    hit
}

#' The PDAC Xenium store used in the xenpanc vignette
#'
#' Returns the path of `XZARR`, a SpatialData Zarr store made from 10x
#' Genomics' FFPE human ductal adenocarcinoma Xenium dataset (Human
#' Immuno-Oncology Profiling Panel; 380 genes, 235,099 cells). The first call
#' downloads a 2.0 GB zip from the Open Storage Network (no egress charge)
#' into the BiocFileCache and unzips it there, needing about 4.1 GB in
#' total; later calls return the cached path.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the unzipped `XZARR` store.
#' @seealso `inst/scripts/make-XZARR.md` for how the store was made.
#' @examples
#' if (resourceCached("xenpancStore") &&
#'     requireNamespace("spatialdataR", quietly = TRUE)) {
#'     sd <- spatialdataR::readSpatialData(xenpancStore(), images = FALSE,
#'         labels = FALSE, shapes = FALSE, points = FALSE)
#'     print(spatialdataR::table(sd))
#' }
#' @export
xenpancStore <- function(bfc = NULL, force = FALSE)
    .osnGet("xenpancStore", bfc, force)

#' The HER2+ breast cancer Xenium store (Janesick et al., Replicate 1)
#'
#' Returns the path of `her2posXenium.zarr`, a SpatialData Zarr store made
#' from 10x Genomics' FFPE human breast cancer Xenium preview dataset,
#' Replicate 1 (Janesick et al. 2023, Nature Communications 14, 8353):
#' the 313-gene Breast Cancer Tumor Microenvironment panel (280
#' predesigned, 33 custom), 167,780 cells, Xenium Onboard Analysis 1.0.1.
#' The store holds the morphology focus and MIP images, so it is larger
#' than [xenpancStore()]. The first call downloads a 3.7 GB zip from the
#' Open Storage Network (no egress charge) into the BiocFileCache, checks
#' its MD5 and unzips it there, needing about 8 GB in total; later calls
#' return the cached path.
#'
#' It follows Xenium 1.x conventions, which differ from those of the
#' pancreas store: integer `cell_id`, `-1` for unassigned transcripts.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the unzipped `her2posXenium.zarr`.
#' @seealso `inst/scripts/make-her2pos-store.md` for what is known of how
#'   the store was made.
#' @examples
#' if (resourceCached("her2posStore") &&
#'     requireNamespace("spatialdataR", quietly = TRUE)) {
#'     sd <- spatialdataR::readSpatialData(her2posStore(), images = FALSE,
#'         labels = FALSE, shapes = FALSE, points = FALSE)
#'     print(spatialdataR::table(sd))
#' }
#' @export
her2posStore <- function(bfc = NULL, force = FALSE)
    .osnGet("her2posStore", bfc, force)

#' The HER2+ breast cancer Xenium store (Janesick et al., Replicate 2)
#'
#' Returns the path of `her2posRep2.zarr`, a SpatialData Zarr store made
#' from Replicate 2 of the dataset behind [her2posStore()]: a technical
#' replicate, another section of the same biopsy (Janesick et al. 2023,
#' Nature Communications 14, 8353; GEO GSM7780154). Same 313-gene panel
#' and Xenium Onboard Analysis 1.0.1; 118,752 cells, 31,997,227
#' transcripts. Like Replicate 1's store it holds the morphology focus and
#' MIP images and follows Xenium 1.x conventions (integer `cell_id`, `-1`
#' for unassigned transcripts). The first call downloads a 3.3 GB zip from
#' the Open Storage Network (no egress charge) into the BiocFileCache,
#' checks its MD5 and unzips it there, needing about 7 GB in total; later
#' calls return the cached path.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the unzipped `her2posRep2.zarr`.
#' @seealso `inst/scripts/make-her2pos-rep2-store.md` for how the store was
#'   made, by `inst/scripts/stores/xenium-to-store.R`.
#' @examples
#' if (resourceCached("her2posRep2Store") &&
#'     requireNamespace("spatialdataR", quietly = TRUE)) {
#'     sd <- spatialdataR::readSpatialData(her2posRep2Store(), images = FALSE,
#'         labels = FALSE, shapes = FALSE, points = FALSE)
#'     print(spatialdataR::table(sd))
#' }
#' @export
her2posRep2Store <- function(bfc = NULL, force = FALSE)
    .osnGet("her2posRep2Store", bfc, force)

#' The Xenium Prime 5K breast cancer store
#'
#' Returns the path of `XZBREAST5K.zarr`, a SpatialData Zarr store made
#' from 10x Genomics' Xenium Prime FFPE human breast cancer dataset
#' (Xenium Onboard Analysis 3.0.0): 5,101 genes (5,001 predesigned, 100
#' custom), 699,110 cells, 109.4 million transcripts. The store has no
#' images: they were left out of the conversion to keep it within memory.
#' The first call downloads a 2.2 GB zip from the Open Storage Network (no
#' egress charge) into the BiocFileCache, checks its MD5 and unzips it
#' there, needing about 5.2 GB in total; later calls return the cached
#' path.
#'
#' Counts are in assay `"X"` of `table()` and coordinates in its
#' reducedDim `"spatial"`, as for [xenpancStore()]. `colData` column
#' `segmentation_method` records how each cell was segmented: by interior
#' stain (18S) for 555,829 cells, by boundary stain (ATP1A1, CD45,
#' E-cadherin) for 100,621, and by 5 µm nucleus expansion for 42,660.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the unzipped `XZBREAST5K.zarr`.
#' @seealso `inst/scripts/make-XZBREAST5K.md` for how the store was made;
#'   `inst/scripts/timing/` for timing RCTD on it.
#' @examples
#' if (resourceCached("xzbreast5kStore") &&
#'     requireNamespace("spatialdataR", quietly = TRUE)) {
#'     sd <- spatialdataR::readSpatialData(xzbreast5kStore(), images = FALSE,
#'         labels = FALSE, shapes = FALSE, points = FALSE)
#'     print(spatialdataR::table(sd))
#' }
#' @export
xzbreast5kStore <- function(bfc = NULL, force = FALSE)
    .osnGet("xzbreast5kStore", bfc, force)

#' The single-cell reference used in the xenpanc vignette
#'
#' Returns the path of `FullAtlas_3k_Geosketch.rds`, a Seurat object of 3,000
#' cells: the geosketch of the training set of the PDAC atlas of Oh et al.
#' (2023, Nature Communications 14, 5226), labelled by `CellType1`. The
#' first call downloads it (262 MB) from the Open Storage Network (no egress
#' charge) into the BiocFileCache and checks its MD5; later calls return the
#' cached path. Pass the path to [seuratToReference()].
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the cached `.rds` file.
#' @seealso `inst/scripts/make-reference.md` for where the file comes from.
#' @examples
#' if (resourceCached("xenpancReference") &&
#'     requireNamespace("SeuratObject", quietly = TRUE)) {
#'     ref <- seuratToReference(xenpancReference(), labelCol = "CellType1",
#'                              drop_types = "Endocrine")
#'     print(table(ref$cell_type))
#' }
#' @export
xenpancReference <- function(bfc = NULL, force = FALSE)
    .osnGet("xenpancReference", bfc, force)

#' The fitted result of the xenpanc vignette
#'
#' Returns the path of `xenpanc_result_0.0.4.rds`, the object
#' [rctdSplitTiled()] returned for the vignette's section and reference: a
#' `SingleCellExperiment` of 375 genes by 217,244 fitted cells, with the
#' `X` and `purified` assays, the RCTD and SPLIT results in `colData`, and
#' the per-tile diagnostics and journey in `metadata`. The fit takes one to
#' three hours on a laptop; this lets the auditing steps run without it.
#' The first call downloads it (54 MB) from the Open Storage Network (no egress charge)
#' into the BiocFileCache and checks its MD5; later calls return the cached
#' path.
#'
#' RCTD is not deterministic, and this is the result of one run, made with
#' `set.seed(20261212)` before the call, as in the vignette. A re-fit with
#' that seed and the same software should reproduce it; a re-fit without
#' it will differ in a few hundred cells.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the cached `.rds` file.
#' @seealso `inst/scripts/make-result.md` for how the result was made;
#'   [fitResult()], of which this is `fitResult("xenpanc")`.
#' @examples
#' if (resourceCached("xenpancResult")) {
#'     res <- readRDS(xenpancResult())
#'     print(table(res$spot_class))
#' }
#' @export
xenpancResult <- function(bfc = NULL, force = FALSE)
    fitResult("xenpanc", bfc = bfc, force = force)

#' The Wu breast atlas reference restricted to the 5K breast panel
#'
#' Returns the path of `ref_wu_5k.rds`, a reference from
#' [cellTypeReference()]: Wu et al. (2021) `celltype_major`, 9 types,
#' 100,064 cells, restricted to the 5,021 genes of the Xenium Prime 5K
#' breast panel ([xzbreast5kStore()]) that Wu has, 105 of them after
#' renaming older symbols. It is the reference [xzbreast5kResult()] was
#' fitted against. The first call downloads it (84 MB) from the Open
#' Storage Network into the BiocFileCache and checks its MD5; later calls
#' return the cached path.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the cached `.rds` file.
#' @seealso `inst/scripts/references/build_wu_5k.R`, which built it, and
#'   `inst/scripts/make-xzbreast5k-result.md`.
#' @examples
#' if (resourceCached("xzbreast5kReference")) {
#'     ref <- readRDS(xzbreast5kReference())
#'     print(table(ref$celltype_major))
#' }
#' @export
xzbreast5kReference <- function(bfc = NULL, force = FALSE)
    .osnGet("xzbreast5kReference", bfc, force)

#' The Chromium Flex reference from the HER2+ Xenium block
#'
#' Returns the path of `ref_her2pos_flex.rds`, a reference from
#' [cellTypeReference()]: Chromium Flex (scFFPE-seq) on curls of the same
#' FFPE block as the HER2+ Xenium sections ([her2posStore()],
#' [her2posRep2Store()]; Janesick et al. 2023), GEO GSM7782698, with the
#' authors' labels (GSE243275, sheet `scFFPE-Seq`) in `colData` column
#' `Annotation`. 17 types and 26,043 cells, after dropping the "Hybrid"
#' labels (annotated doublets). The whole transcriptome is kept, 37,133
#' genes, so it serves any panel. The first call downloads it (182 MB)
#' from the Open Storage Network into the BiocFileCache and checks its MD5;
#' later calls return the cached path.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the cached `.rds` file.
#' @seealso `inst/scripts/references/build_breast_refs.R`, which built it
#'   from GEO, and [wuReference()].
#' @examples
#' if (resourceCached("her2posFlexReference")) {
#'     ref <- readRDS(her2posFlexReference())
#'     print(table(ref$Annotation))
#' }
#' @export
her2posFlexReference <- function(bfc = NULL, force = FALSE)
    .osnGet("her2posFlexReference", bfc, force)

#' The Wu breast cancer atlas reference, at two label levels
#'
#' Returns the path of `ref_wu_major_minor.rds`, a reference from
#' [cellTypeReference()]: the breast cancer atlas of Wu et al. (2021, Nature
#' Genetics; 26 tumours, 3' Chromium), GEO GSE176078, 29,733 genes by
#' 100,064 cells, the whole transcriptome. Five older symbols are renamed
#' to current HGNC ones (SDPR, PROL1, KIAA0101, C8orf4, FAM46C). `colData`
#' has both of the authors' label levels: `celltype_major` (9 types), which
#' `metadata(ref)$labelCol` names, and `celltype_minor` (29 types, each
#' within one major type). To fit at the finer level, set
#' `metadata(ref)$labelCol <- "celltype_minor"`: the fit reads only the
#' counts and that column. The first call downloads it (405 MB) from the
#' Open Storage Network into the BiocFileCache and checks its MD5; later
#' calls return the cached path.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the cached `.rds` file.
#' @seealso `inst/scripts/references/build_breast_refs.R`, which built it
#'   from GEO, and [her2posFlexReference()].
#' @examples
#' if (resourceCached("wuReference")) {
#'     ref <- readRDS(wuReference())
#'     print(table(ref$celltype_major))
#'     ## to fit at the finer level
#'     S4Vectors::metadata(ref)$labelCol <- "celltype_minor"
#' }
#' @export
wuReference <- function(bfc = NULL, force = FALSE)
    .osnGet("wuReference", bfc, force)

#' The fitted result for the whole 5K breast section
#'
#' Returns the path of `xzbreast5k_wu_major_0.0.20.rds`, the object
#' [rctdSplitTiled()] returned for the whole Xenium Prime 5K breast section
#' ([xzbreast5kStore()]) against [xzbreast5kReference()]. It is a
#' `SingleCellExperiment` of 5,021 genes by 539,851 fitted cells (of
#' 699,110), with the `X` and `purified` assays, the RCTD and SPLIT
#' results in `colData`, and the per-tile diagnostics and journey in
#' `metadata`. The fit took 2 h 37 min on 16 cores. The first call
#' downloads it (206 MB) from the Open Storage Network into the
#' BiocFileCache and checks its MD5; later calls return the cached path.
#'
#' RCTD is not deterministic. This is one run, made with
#' `set.seed(20261228)` before the call. A re-fit with that seed and the
#' same software should reproduce it.
#'
#' @inheritParams cachedZarrStore
#' @return character(1), the path of the cached `.rds` file.
#' @seealso `inst/scripts/make-xzbreast5k-result.md` for how the result was
#'   made, and the R session that made it, beside it on OSN as
#'   `xzbreast5k_wu_major_0.0.20_session.txt`; [fitResult()], of which
#'   this is `fitResult("xzbreast5k")`.
#' @examples
#' if (resourceCached("xzbreast5kResult")) {
#'     res <- readRDS(xzbreast5kResult())
#'     print(table(res$spot_class))
#' }
#' @export
xzbreast5kResult <- function(bfc = NULL, force = FALSE)
    fitResult("xzbreast5k", bfc = bfc, force = force)
