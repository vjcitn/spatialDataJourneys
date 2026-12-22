# The PDAC Xenium store used in the xenpanc vignette

Returns the path of \`XZARR\`, a SpatialData Zarr store made from 10x
Genomics' FFPE human ductal adenocarcinoma Xenium dataset (Human
Immuno-Oncology Profiling Panel; 380 genes, 235,099 cells). The first
call downloads a 2.0 GB zip from the Open Storage Network (no egress
charge) into the BiocFileCache and unzips it there, needing about 4.1 GB
in total; later calls return the cached path.

## Usage

``` r
xenpancStore(bfc = NULL, force = FALSE)
```

## Arguments

- bfc:

  a \`BiocFileCache\`; the default is the user's default cache.

- force:

  logical(1); \`TRUE\` re-downloads and re-unzips.

## Value

character(1), the path of the unzipped \`XZARR\` store.

## See also

\`inst/scripts/make-XZARR.md\` for how the store was made.

## Examples

``` r
if (FALSE) { # \dontrun{
sd <- spatialdataR::readSpatialData(xenpancStore(), images = FALSE)
} # }
```
