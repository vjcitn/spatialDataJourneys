# Retrieve, cache and unzip a zipped SpatialData Zarr store

Downloads a zip archive of a Zarr store into a BiocFileCache (once),
unzips it beside the cached archive on first use, and returns the path
of the store, ready for \`spatialdataR::readSpatialData()\`. Later calls
find both the archive and the unzipped store and do no network or disk
work beyond checking that they exist.

## Usage

``` r
cachedZarrStore(url, md5 = NULL, bfc = NULL, force = FALSE)
```

## Arguments

- url:

  character(1), the URL of the zip archive.

- md5:

  optional character(1), the archive's expected MD5. Checked after
  download; a download is added to the cache only when complete and
  matching, so an interrupted or corrupt one is never reused.

- bfc:

  a \`BiocFileCache\`; the default is the user's default cache.

- force:

  logical(1); \`TRUE\` re-downloads and re-unzips.

## Value

character(1), the path of the unzipped store.

## Details

The store is the directory holding \`zarr.json\`: either the top of the
archive or its single top-level directory (as when \`XZARR/\` itself was
zipped).

## See also

\`inst/scripts/make-XZARR.md\` for the provenance of the store used in
the \`xenpanc\` vignette.

## Examples

``` r
if (FALSE) { # \dontrun{
path <- cachedZarrStore("https://.../XZARR.zip")
sd <- spatialdataR::readSpatialData(path, images = FALSE)
} # }
```
