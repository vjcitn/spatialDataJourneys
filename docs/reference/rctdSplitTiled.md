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

  the section: a SingleCellExperiment such as
  [`table()`](https://rdrr.io/r/base/table.html) of a `SpatialData`
  object, or a SpatialExperiment.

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

An object of the class of `x`; see Details.

## Details

The section is used as it comes, typically `table(sd)` for a
`SpatialData` object `sd`: a SingleCellExperiment whose counts are assay
`"X"` and whose cell coordinates are `reducedDim(, "spatial")`. A
SpatialExperiment with a `counts` assay and `spatialCoords` works
equally. No conversion step is needed or wanted.

**Coordinate space.** Coordinates are used as the object carries them.
For a Xenium table they are in the intrinsic space, which is already
microns. The store's transformation to `"global"` is a scale of 4.706,
`1 / 0.2125`, the reciprocal of the pixel size, so `"global"` is image
pixels; applying it would rescale every distance, so it is not applied.
`CTunit()` returns the NGFF placeholder `"unit"` and is no guide.

The result is the input object, of the same class, restricted to the
fitted cells and the genes shared with the reference, following a
convention rather than a new class: the input's assays and `colData` are
kept, a `purified` assay is added when purification ran, and `colData`
gains columns `tile`, `spot_class`, `first_type`, `second_type`,
`split_applied`, and `weights` as a cells-by-types matrix column, which
inherits subsetting for free. RCTD's other per-cell outputs are kept
alongside, prefixed `rctd_`: `first_class`, `second_class`, `conv_all`,
`conv_doublet`, `min_score`, `singlet_score`, and the matrix columns
`weights_full` and `weights_unconfident`.

Per-tile diagnostics – cells, timings, `sigma`, where sigma was read
from, and peak memory – are in `metadata(x)$tiles`. Per-tile RCTD state
is in `metadata(x)$rctd_tiles`, a list by tile of `config`,
`proportions` (the fitted platform effect), `gene_list_reg`,
`gene_list_bulk`, `cell_type_info` and `log`, RCTD's console output
including the sigma search. The reference's own history is in
`metadata(x)$reference_journey`.

Only fitted cells are returned; cells the fit rejected for depth are
absent, and their number is recorded in the journey. Where purification
was restricted by `splitParams(cell_classes=)`, cells outside those
classes carry their raw counts in the `purified` assay and
`split_applied` is `FALSE`, so no cell silently acquires a purified
profile it never received.

**This function is not deterministic.** RCTD (spacexr's `chooseSigmaC`)
estimates each tile's `sigma` from a random sample of `N_fit = 1000`
cells, drawn with [`sample()`](https://rdrr.io/r/base/sample.html) from
the caller's random number stream. A different sample can select a
different `sigma`, hence a different likelihood table, and cells near a
decision boundary change `spot_class` or `first_type`; SPLIT, being
deterministic given the weights, inherits the change. On the 24-tile
PDAC section, two unseeded runs chose the same `sigma` in 9 tiles, where
no cell changed class, and `sigma`s 0.01–0.06 apart in 15, where 389 of
217,244 cells did. This function does not set a seed. To reproduce a
result, call [`set.seed()`](https://rdrr.io/r/base/Random.html)
immediately before `rctdSplitTiled()`; the seed then belongs in your
script, next to the call.

**Interrupted runs stay reproducible.** Tiles draw from the stream in
order, so each cached tile also saves `.Random.seed` as its fit left it.
On resume, before fitting the first tile not in the cache, the state
saved by the tile before it is restored, and when every tile is cached
the last tile's state is restored before returning. A run that is
interrupted and resumed therefore gives the same result, and leaves the
stream in the same place, as one that was not, whatever the stream was
doing in between. This restores the state your seed produced; it does
not choose a seed. Tile files written before 0.0.3 carry no state;
resuming past them warns, and the journey says so.
