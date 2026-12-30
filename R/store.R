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
#' \dontrun{
#' path <- cachedZarrStore("https://.../XZARR.zip")
#' sd <- spatialdataR::readSpatialData(path, images = FALSE)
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
#' \dontrun{
#' sd <- spatialdataR::readSpatialData(xenpancStore(), images = FALSE)
#' }
#' @export
xenpancStore <- function(bfc = NULL, force = FALSE)
    cachedZarrStore(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/xen2panc.zarr.zip"),
                    md5 = "8f6f8eeb0a3b30a26c97feffba008199",
                    bfc = bfc, force = force)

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
#' \dontrun{
#' ## 3.7 GB download on first use
#' sd <- spatialdataR::readSpatialData(her2posStore(), images = FALSE)
#' }
#' @export
her2posStore <- function(bfc = NULL, force = FALSE)
    cachedZarrStore(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/her2posbrcaXZarr.zip"),
                    md5 = "ec78ac4ebcbf8afb837767300229130a",
                    bfc = bfc, force = force)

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
#' \dontrun{
#' ## 3.3 GB download on first use
#' sd <- spatialdataR::readSpatialData(her2posRep2Store(), images = FALSE)
#' }
#' @export
her2posRep2Store <- function(bfc = NULL, force = FALSE)
    cachedZarrStore(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/her2posRep2.zarr.zip"),
                    md5 = "1b173f8cceb443d4abaefdb997a1090a",
                    bfc = bfc, force = force)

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
#' \dontrun{
#' ## 2.2 GB download on first use
#' sd <- spatialdataR::readSpatialData(xzbreast5kStore())
#' }
#' @export
xzbreast5kStore <- function(bfc = NULL, force = FALSE)
    cachedZarrStore(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/xzbr5k.zip"),
                    md5 = "a8214593fb2c7e6ac8b5d7ff77cd308b",
                    bfc = bfc, force = force)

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
#' \dontrun{
#' ref <- seuratToReference(xenpancReference(), labelCol = "CellType1",
#'                          drop_types = "Endocrine")
#' }
#' @export
xenpancReference <- function(bfc = NULL, force = FALSE) {
    stopifnot(is.logical(force), length(force) == 1L)
    .needPkg("BiocFileCache", "cache the downloaded reference")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    .cachedDownload(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/FullAtlas_3k_Geosketch.rds"),
                    md5 = "c52879f2f65eadd0b476116218dc9d49",
                    bfc = bfc, force = force)
}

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
#' @seealso `inst/scripts/make-result.md` for how the result was made.
#' @examples
#' \dontrun{
#' res <- readRDS(xenpancResult())
#' }
#' @export
xenpancResult <- function(bfc = NULL, force = FALSE) {
    stopifnot(is.logical(force), length(force) == 1L)
    .needPkg("BiocFileCache", "cache the downloaded result")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    .cachedDownload(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/xenpanc_result_0.0.4.rds"),
                    md5 = "13a0a7ae9d8eeb83400c1212b36d4202",
                    bfc = bfc, force = force)
}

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
#' \dontrun{
#' ## downloads 84 MB on first use
#' ref <- readRDS(xzbreast5kReference())
#' }
#' @export
xzbreast5kReference <- function(bfc = NULL, force = FALSE) {
    stopifnot(is.logical(force), length(force) == 1L)
    .needPkg("BiocFileCache", "cache the downloaded reference")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    .cachedDownload(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/ref_wu_5k.rds"),
                    md5 = "da0945b0172e76621c6d426f70f55b09",
                    bfc = bfc, force = force)
}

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
#' \dontrun{
#' ## downloads 182 MB on first use
#' ref <- readRDS(her2posFlexReference())
#' }
#' @export
her2posFlexReference <- function(bfc = NULL, force = FALSE) {
    stopifnot(is.logical(force), length(force) == 1L)
    .needPkg("BiocFileCache", "cache the downloaded reference")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    .cachedDownload(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/ref_her2pos_flex.rds"),
                    md5 = "6104e6c400b755051c4533836bd5ae76",
                    bfc = bfc, force = force)
}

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
#' \dontrun{
#' ## downloads 405 MB on first use
#' ref <- readRDS(wuReference())
#' S4Vectors::metadata(ref)$labelCol <- "celltype_minor"
#' }
#' @export
wuReference <- function(bfc = NULL, force = FALSE) {
    stopifnot(is.logical(force), length(force) == 1L)
    .needPkg("BiocFileCache", "cache the downloaded reference")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    .cachedDownload(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/ref_wu_major_minor.rds"),
                    md5 = "fa465d2fcfd19a075bd8121f82561164",
                    bfc = bfc, force = force)
}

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
#'   `xzbreast5k_wu_major_0.0.20_session.txt`.
#' @examples
#' \dontrun{
#' ## downloads 206 MB on first use
#' res <- readRDS(xzbreast5kResult())
#' }
#' @export
xzbreast5kResult <- function(bfc = NULL, force = FALSE) {
    stopifnot(is.logical(force), length(force) == 1L)
    .needPkg("BiocFileCache", "cache the downloaded result")
    if (is.null(bfc)) bfc <- BiocFileCache::BiocFileCache(ask = FALSE)
    .cachedDownload(paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
                           "BiocXenZarr/xzbreast5k_wu_major_0.0.20.rds"),
                    md5 = "8361a4acfc9738c6e0f9a6a364fd78cc",
                    bfc = bfc, force = force)
}
