# Check a reference against a panel before committing to a long fit

Reproduces the filtering that `createRctd` will apply, and reports what
each candidate per-cell depth threshold costs, per cell type.

## Usage

``` r
validateReference(
  ref,
  panel,
  rctd = rctdParams(),
  thresholds = c(0, 10, 25, 50, 100),
  hard_floor = 12L,
  error = TRUE
)
```

## Arguments

- ref:

  a reference from
  [`cellTypeReference`](https://github.com/vjcitn/spatialDataJourneys/reference/cellTypeReference.md).

- panel:

  genes measured by the experiment, typically `rownames(x)`.

- rctd:

  parameters from
  [`rctdParams`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdParams.md);
  its `ref_UMI_min` and `ref_n_cells_min` are the ones checked.

- thresholds:

  depth thresholds to tabulate for comparison.

- hard_floor:

  cells per type below which `createRctd` refuses outright,
  independently of `ref_n_cells_min`. Observed to be 12; it is a
  parameter because it is not documented and may vary.

- error:

  stop when the configured threshold fails, rather than only warning.

## Value

Invisibly, a `DataFrame` with one row per threshold: cells surviving,
types surviving, and the smallest type.

## Details

This exists because the failure it catches is expensive and arrives
late. A reference restricted to a targeted panel has per-cell totals one
to two orders of magnitude smaller than its whole-transcriptome totals,
so a depth threshold chosen for the latter removes most of the reference
when applied to the former – and the resulting "need a minimum of N
cells for each cell type" error surfaces only when the first tile is
fitted, which can be twenty minutes into a run.
