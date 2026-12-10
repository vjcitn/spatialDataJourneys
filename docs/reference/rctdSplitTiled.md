# Deconvolve and purify a section over resumable tiles

Fits RCTD tile by tile, pools the tiles, and optionally purifies the
pooled result with SPLIT. Each tile is cached on completion, so a run
interrupted at any point resumes without recomputing finished work.

## Usage

``` r
rctdSplitTiled(
  x,
  reference,
  tiles = tileGrid(6L, 4L),
  rctd = rctdParams(),
  split = splitParams(),
  cache = tileCache(),
  validate = TRUE,
  verbose = TRUE
)
```

## Arguments

- x:

  a SpatialExperiment, as from
  [`asSpatialExperiment`](https://github.com/vjcitn/spatialDataJourneys/reference/asSpatialExperiment.md).

- reference:

  a reference from
  [`cellTypeReference`](https://github.com/vjcitn/spatialDataJourneys/reference/cellTypeReference.md).

- tiles:

  a specification from
  [`tileGrid`](https://github.com/vjcitn/spatialDataJourneys/reference/tileGrid.md)
  and relatives.

- rctd:

  parameters from
  [`rctdParams`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdParams.md).

- split:

  parameters from
  [`splitParams`](https://github.com/vjcitn/spatialDataJourneys/reference/splitParams.md).

- cache:

  from
  [`tileCache`](https://github.com/vjcitn/spatialDataJourneys/reference/tileCache.md).

- validate:

  run
  [`validateReference`](https://github.com/vjcitn/spatialDataJourneys/reference/validateReference.md)
  first. Leave this on: it turns a failure that would otherwise surface
  on the first tile into one that surfaces in seconds.

- verbose:

  report progress and resident memory per tile.

## Value

A SpatialExperiment; see Details.

## Details

The result is a plain SpatialExperiment following a convention rather
than a new class: assays `counts` and (when purification ran)
`purified`; `colData` columns `tile`, `spot_class`, `first_type`,
`second_type`, `split_applied`, and `weights` as a cells-by-types matrix
column, which inherits subsetting for free. Per-tile diagnostics are in
`metadata(x)$tiles` and the reference's own history in
`metadata(x)$reference_journey`.

Only fitted cells are returned; cells the fit rejected for depth are
absent, and their number is recorded in the journey. Where purification
was restricted by `splitParams(cell_classes=)`, cells outside those
classes carry their raw counts in the `purified` assay and
`split_applied` is `FALSE`, so no cell silently acquires a purified
profile it never received.
