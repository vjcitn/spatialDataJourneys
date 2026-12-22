# Principal components of a reference, on all genes or on a panel

Log-normalises the reference and computes its principal components,
either over all genes or restricted to a gene set – typically the panel,
`rownames(x)`. The two views answer different questions: over all genes,
whether the labelled types are distinct at all; over the panel, whether
they are distinct in the genes the spatial fit can see. Types that
separate in the first and merge in the second are types the fit cannot
be expected to tell apart.

## Usage

``` r
referencePCA(ref, genes = NULL, ntop = 2000L, ncomp = 20L, name = "PCA")
```

## Arguments

- ref:

  a reference from
  [`cellTypeReference`](https://github.com/vjcitn/spatialDataJourneys/reference/cellTypeReference.md).

- genes:

  genes to restrict to, such as the panel. Genes absent from the
  reference are ignored and counted in the journey. Defaults to all.

- ntop:

  number of most variable genes to decompose; all genes in use when
  fewer.

- ncomp:

  number of components to keep.

- name:

  name of the `colData` column and `metadata` entry; use different names
  to keep several views side by side. An earlier PCA of the same name is
  replaced; any other column of that name, including the cell-type
  labels, is an error.

## Value

`ref`, with the components added; see Details.

## Details

Normalisation is over the genes in use: each cell is scaled to the
median total of those genes and `log1p` transformed, so a panel view is
not distorted by depth in genes the panel does not measure. Cells with
no counts in those genes get `NA` components. The `ntop` most variable
genes are then centred, not scaled, and decomposed with
[`stats::prcomp`](https://rdrr.io/r/stats/prcomp.html).

The components are stored as a cells-by-components matrix column of
`colData(ref)`, named `name`, so they subset with the reference and the
reference remains a plain SummarizedExperiment. The rotation, variance
explained, and the genes used are in `metadata(ref)$pca[[name]]`.

## Examples

``` r
m <- matrix(rpois(600, 3), 30, 20,
            dimnames = list(paste0("g", 1:30), paste0("c", 1:20)))
m[1:5, 1:10] <- m[1:5, 1:10] + 20
ref <- cellTypeReference(m, rep(c("A", "B"), each = 10), source = "toy")
ref <- referencePCA(ref, ncomp = 3)
head(ref$PCA)
#>         PC1        PC2         PC3
#> c1 2.056752  1.1725327 -1.00057459
#> c2 1.631481 -0.2685220  1.02499374
#> c3 2.147303  0.2818303  0.39489302
#> c4 1.858152 -0.8175179  0.08502425
#> c5 1.911573  0.9539254  0.20381312
#> c6 2.311875 -1.5676477 -0.03152542
S4Vectors::metadata(ref)$pca$PCA$percent_var
#> [1] 39.575706  9.402752  8.529715
```
