# The single-cell reference used in the xenpanc vignette

Returns the path of \`FullAtlas_3k_Geosketch.rds\`, a Seurat object of
3,000 cells: the geosketch of the training set of the PDAC atlas of Oh
et al. (2023, Nature Communications 14, 5226), labelled by
\`CellType1\`. The first call downloads it (262 MB) from the Open
Storage Network (no egress charge) into the BiocFileCache and checks its
MD5; later calls return the cached path. Pass the path to
\[seuratToReference()\].

## Usage

``` r
xenpancReference(bfc = NULL, force = FALSE)
```

## Arguments

- bfc:

  a \`BiocFileCache\`; the default is the user's default cache.

- force:

  logical(1); \`TRUE\` re-downloads and re-unzips.

## Value

character(1), the path of the cached \`.rds\` file.

## See also

\`inst/scripts/make-reference.md\` for where the file comes from.

## Examples

``` r
if (FALSE) { # \dontrun{
ref <- seuratToReference(xenpancReference(), labelCol = "CellType1",
                         drop_types = "Endocrine")
} # }
```
