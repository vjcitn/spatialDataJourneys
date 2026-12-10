# Read a SpatialData store as a SpatialExperiment

Pulls the table and its cell coordinates out of an OME-Zarr spatialdata
store and returns the SpatialExperiment that the fitting code consumes,
dropping negative-control features and recording what was dropped.

## Usage

``` r
asSpatialExperiment(
  sdata,
  table = 1L,
  space = c("intrinsic", "global"),
  drop_controls = TRUE,
  control_pattern = "^(NegControl|Unassigned|BLANK|antisense)",
  dimred = "spatial",
  verbose = TRUE,
  ...
)
```

## Arguments

- sdata:

  a `SpatialData` object, or a path to a Zarr store.

- table:

  which table element to use, by name or index.

- space:

  coordinate space. Only `"intrinsic"` is applied; `"global"` is refused
  with an explanation rather than silently rescaling.

- drop_controls:

  drop features matching `control_pattern`. They belong in
  [`panelQC`](https://github.com/vjcitn/spatialDataJourneys/reference/panelQC.md),
  not in a deconvolution fit.

- control_pattern:

  regular expression identifying control features.

- dimred:

  name of the `reducedDim` holding cell coordinates.

- verbose:

  report what was found.

- ...:

  passed to `readSpatialData` when `sdata` is a path; images, labels and
  shapes are not read by default since only the table is needed.

## Value

A SpatialExperiment with a `counts` assay, `spatialCoords`, and a
journey.

## Details

**Coordinate space.** A Xenium store's cell coordinates are already in
microns in their intrinsic space; the single scale transformation to the
`"global"` space is 4.706, which is `1 / 0.2125`, the reciprocal of the
pixel size – so `"global"` is image pixels, not physical units. Applying
the transformation therefore converts correct micron coordinates into
pixel coordinates, which silently rescales every distance the fit
depends on. `space = "intrinsic"` leaves them alone and is the default;
`"global"` warns. Note that `CTunit()` is not a reliable guide here,
since it returns the NGFF placeholder `"unit"`.
