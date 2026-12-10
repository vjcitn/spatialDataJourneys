# Assemble a minimal cell type reference bound to its provenance

Strips a reference down to what reference-based deconvolution actually
consumes – a counts matrix and one label per cell – and records in the
journey the decisions that produced it.

## Usage

``` r
cellTypeReference(
  counts,
  labels,
  source,
  drop_types = character(),
  labelCol = "cell_type",
  notes = character(),
  derivation = "supplied as counts"
)
```

## Arguments

- counts:

  gene x cell matrix, sparse or dense, with both dimnames.

- labels:

  cell type per cell, coercible to factor, length `ncol(counts)`.

- source:

  character description of where the reference came from: a file, an
  accession, a publication. Recorded verbatim in the journey.

- drop_types:

  cell types to remove, e.g. a type the panel cannot distinguish.
  Removed before any count is taken.

- labelCol:

  name to give the label column in `colData`.

- notes:

  further provenance worth keeping, as a character vector.

- derivation:

  how the counts were obtained, when they were not read as counts
  directly; see
  [`seuratToReference`](https://github.com/vjcitn/spatialDataJourneys/reference/seuratToReference.md).

## Value

A SummarizedExperiment with one `counts` assay, one label column, and a
journey.

## Details

Integrality is recorded but not required. A reference assembled from
several platforms typically carries estimated, non-integer counts from
its plate-based constituents, which is legitimate: RCTD needs
within-cell proportionality, not integers, and is called downstream with
`require_int = FALSE`. What matters is that values are finite,
non-negative, and named in both dimensions.

## See also

[`seuratToReference`](https://github.com/vjcitn/spatialDataJourneys/reference/seuratToReference.md)
to recover counts from a Seurat object,
[`validateReference`](https://github.com/vjcitn/spatialDataJourneys/reference/validateReference.md)
to check the reference against a panel before committing to a long fit.

## Examples

``` r
m <- matrix(rpois(60, 3), 10, 6,
            dimnames = list(paste0("g", 1:10), paste0("c", 1:6)))
ref <- cellTypeReference(m, rep(c("A", "B"), each = 3), source = "toy")
#> Error in methods::as(m, "CsparseMatrix"): no method or default for coercing “matrix” to “CsparseMatrix”
journey(ref)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'x' in selecting a method for function 'metadata': object 'ref' not found
```
