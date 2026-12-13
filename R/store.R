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
#'   once, after download and before unzipping; a mismatch removes the
#'   cache entry and stops.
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
        hit <- BiocFileCache::bfcquery(bfc, url, field = "fpath", exact = TRUE)
        if (nrow(hit))
            unlink(.unzipDir(BiocFileCache::bfcrpath(bfc, rids = hit$rid[1L])),
                   recursive = TRUE)
    }
    zip <- .cachedDownload(url, md5 = md5, bfc = bfc, force = force)
    exdir <- .unzipDir(zip)
    if (!dir.exists(exdir)) .unzipStore(zip, exdir)
    .findStore(exdir)
}

## Path of `url` in `bfc`, downloading it if absent (or if `force`). The MD5
## is checked once, after a download; a mismatch removes the entry and stops.
.cachedDownload <- function(url, md5, bfc, force) {
    hit <- BiocFileCache::bfcquery(bfc, url, field = "fpath", exact = TRUE)
    if (force && nrow(hit)) {
        BiocFileCache::bfcremove(bfc, hit$rid)
        hit <- hit[0L, ]
    }
    if (nrow(hit))
        return(unname(BiocFileCache::bfcrpath(bfc, rids = hit$rid[1L])))
    path <- BiocFileCache::bfcadd(bfc, rname = basename(url), fpath = url,
                                  rtype = "web")
    rid <- names(path)
    path <- unname(path)
    if (!is.null(md5)) {
        got <- unname(tools::md5sum(path))
        if (!identical(tolower(got), tolower(md5))) {
            BiocFileCache::bfcremove(bfc, rid)
            stop("MD5 of the download is ", got, ", expected ", md5,
                 "; the cache entry was removed.", call. = FALSE)
        }
    }
    path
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
