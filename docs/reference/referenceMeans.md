# Per-type mean expression profiles, in a named orientation

Returns each cell type's gene profile as a fraction of that type's total
counts. The orientation is an argument rather than a convention because
downstream consumers disagree: SPLIT's `rctd_free_purify` requires cell
types in *rows* and genes in *columns*, which is the transpose of what
its documentation shows, and supplying the documented orientation fails
with a cell-type mismatch rather than a dimension error.

## Usage

``` r
referenceMeans(
  ref,
  genes = NULL,
  orientation = c("types_x_genes", "genes_x_types")
)
```

## Arguments

- ref:

  a reference from
  [`cellTypeReference`](https://github.com/vjcitn/spatialDataJourneys/reference/cellTypeReference.md).

- genes:

  genes to restrict to, in the order wanted. Defaults to all.

- orientation:

  `"types_x_genes"` (what SPLIT needs) or `"genes_x_types"`.

## Value

A numeric matrix in the requested orientation, rows summing to 1 when
`orientation = "types_x_genes"`.
