# Timing one tile

`rctdTiming()` fits one tile of a section with `rctdSplitTiled()` once per
worker count, each in a new R process, and samples the memory of that
process and its forked workers from outside it with **ps**. `time-tile.R`
runs it on a SpatialData store:

```sh
SDJ_STORE=/path/to/section.zarr SDJ_REF=/path/to/reference.rds \
  Rscript time-tile.R <outdir> 1 2 4
```

It writes `<outdir>/timing.csv` (one row per setting), `<outdir>/memory.csv`
(the samples) and `<outdir>/c<k>/run.log`. It needs R and the CRAN
packages callr and ps, which run on Linux, macOS and Windows; nothing
else. On macOS it keeps the machine awake with `caffeinate`; elsewhere,
set the power plan by hand.

## Results: Xenium Prime 5K breast section (XZBREAST5K)

`xzbreast5kStore()` retrieves the store; its provenance is in
`../make-XZBREAST5K.md`.
Reference: Wu et al. (2021) `celltype_major`, 9 types, restricted to the
5,021 panel genes Wu has. Tile: the 10,000 cells nearest the median
position, a square 1,037 µm across. `ref_UMI_min = 25`, other parameters
at their defaults, seed 20261228. Machine: Apple silicon, 10 logical CPUs,
32 GB, macOS, 2026-12-28.

| workers | runRctd | whole run | peak memory |
|---:|---:|---:|---:|
| 1 | 388 s | 398 s | 9.5 GB |
| 2 | 223 s | 234 s | 9.8 GB |
| 4 | 158 s | 170 s | 9.4 GB |
| 4, `rctdTiming()` | 146 s | 160 s | 7.8 GB |

The first three rows come from an earlier standalone script, in which each
child process read the whole 699,110-cell section from the store before
subsetting it. Their peaks therefore include the section. `rctdTiming()`
sends each child the tile alone, so its peak, 7.8 GB over 5 processes, is
the cost of the fit. Compare peaks only within one method.

In every run, 8,308 cells were fitted (1,692 were below the depth floor),
sigma was 0.7, and the calls were identical across worker counts. SPLIT
took about 3 s. At four workers `rctdTiming()` estimates 175 min for the
whole section, by scaling the per-cell time of the tile. That figure
ignores how depth filtering and tile shape vary across the section.
