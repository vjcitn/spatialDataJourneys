# Composition and marker concordance of a fitted section

Composition and marker concordance of a fitted section

## Usage

``` r
cellTypeQC(x, markers = NULL, by = NULL, assay = NULL)
```

## Arguments

- x:

  output of
  [`rctdSplitTiled`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdSplitTiled.md).

- markers:

  named list or character vector of genes expected to mark particular
  called types. When a named list (`list(B.Cells = "MS4A1")`),
  concordance is checked against the named expectation; when unnamed,
  the dominant type is simply reported.

- by:

  optional grouping of cells, length `ncol(x)`, for a composition
  breakdown – a spatial partition, a tile, an annotated region.

- assay:

  assay to take marker counts from; by default `"counts"`, or `"X"` as
  in a table read from a SpatialData store.

## Value

A `DataFrame` of marker concordance: dominant called type, its share of
the marker's counts, and the fold over the runner-up. `metadata()`
carries `composition`, `spot_class` counts and, when `by` is given, the
per-group composition.
