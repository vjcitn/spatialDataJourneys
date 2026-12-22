# Parameters for the RCTD fit

Defaults here are the ones that survived a 235,000-cell section on a 32
GB laptop, and two of them differ from what the fitting code would
otherwise use.

## Usage

``` r
rctdParams(
  UMI_min = NULL,
  UMI_min_sigma = NULL,
  ref_UMI_min = 25,
  ref_n_cells_min = 10L,
  require_int = FALSE,
  rctd_mode = "doublet",
  max_cores = 2L
)
```

## Arguments

- UMI_min, UMI_min_sigma:

  per-cell depth floors for the spatial data. `NULL` derives them from
  the observed depth distribution.

- ref_UMI_min:

  per-cell depth floor for the reference, applied after restriction to
  the shared panel genes.

- ref_n_cells_min:

  minimum cells per reference cell type.

- require_int:

  require integer counts.

- rctd_mode:

  fitting mode passed to `runRctd`; `"doublet"` assigns at most two
  types per cell and is what single-cell resolution platforms want.

- max_cores:

  workers per tile.

## Value

An `sdjParams` list.

## Details

`require_int = FALSE` because a multi-platform reference carries
estimated, non-integer counts from its plate-based constituents;
deconvolution needs within-cell proportionality, not integers.

`max_cores = 2` because memory scales with cells per fork, not with the
number of forks: eight workers on tiles of around 10,000 cells each
reached 25 GB resident and began thrashing, while two workers peaked at
2 GB and finished in 2.6 minutes per tile.

`ref_UMI_min` has no safe default, because the right value depends on
how much of the reference the panel covers. Check it with
[`validateReference`](https://github.com/vjcitn/spatialDataJourneys/reference/validateReference.md)
rather than trusting any number here.

None of these parameters makes the fit deterministic: RCTD samples cells
at random to choose `sigma`. Set a seed before calling
[`rctdSplitTiled`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdSplitTiled.md)
to reproduce a result; see its Details.
