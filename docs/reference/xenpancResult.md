# The fitted result of the xenpanc vignette

Returns the path of \`xenpanc_result_0.0.4.rds\`, the object
\[rctdSplitTiled()\] returned for the vignette's section and reference:
a \`SingleCellExperiment\` of 375 genes by 217,244 fitted cells, with
the \`X\` and \`purified\` assays, the RCTD and SPLIT results in
\`colData\`, and the per-tile diagnostics and journey in \`metadata\`.
The fit takes one to three hours on a laptop; this lets the auditing
steps run without it. The first call downloads it (54 MB) from the Open
Storage Network (no egress charge) into the BiocFileCache and checks its
MD5; later calls return the cached path.

## Usage

``` r
xenpancResult(bfc = NULL, force = FALSE)
```

## Arguments

- bfc:

  a \`BiocFileCache\`; the default is the user's default cache.

- force:

  logical(1); \`TRUE\` re-downloads and re-unzips.

## Value

character(1), the path of the cached \`.rds\` file.

## Details

RCTD is not deterministic, and this is the result of one run, made with
\`set.seed(20261212)\` before the call, as in the vignette. A re-fit
with that seed and the same software should reproduce it; a re-fit
without it will differ in a few hundred cells.

## See also

\`inst/scripts/make-result.md\` for how the result was made.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- readRDS(xenpancResult())
} # }
```
