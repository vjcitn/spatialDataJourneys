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

### Linux, 32 vCPUs (Jetstream2)

The same store, reference, parameters and seed, run with
`rctdTiming()` on a Jetstream2 instance: 32 AMD EPYC-Milan vCPUs,
125.8 GB, Ubuntu, R's reference BLAS, 2026-12-28. Package versions:
spatialDataJourneys 0.0.20, spacexr 1.6.0 (Bioconductor fork), SPLIT
0.3.0, spatialdataR 1.1.0, BiocParallel 1.48.1.

The 10,000-cell tile used on the laptop:

| workers | runRctd | whole run | peak memory | section estimate |
|---:|---:|---:|---:|---:|
| 1 | 1,240 s | 1,294 s | 5.8 GB | 1,468 min |
| 4 | 382 s | 428 s | 17.6 GB | 465 min |
| 8 | 236 s | 288 s | 35.7 GB | 296 min |
| 16 | 169 s | 228 s | 59.5 GB | 224 min |
| 32 | 132 s | 187 s | 111.2 GB | 179 min |

A 30,000-cell tile, the size of one tile of `tileGrid(6L, 4L)` on this
section (25,728 fitted, sigma 0.68):

| workers | runRctd | peak memory | section estimate |
|---:|---:|---:|---:|
| 16 | 376 s | 70.9 GB | 154 min |
| 32 | 280 s | 123.2 GB | 117 min |

On this tile too, 8,308 cells were fitted at every worker count, sigma was
0.7, and the calls were identical (`calls_agree`). One core is about 3.2
times slower than one laptop core: 1,240 s against 388 s. Above 8 workers
the gain is small, and above 16 it is smaller still.

The peak memory column is the summed RSS of the process and its forked
workers. Forked workers share the pages they have not written to, and
the sum counts those pages once per worker, so it overstates real use.
It grows by about 3.4 GB per worker. Even so, at 32 workers on the
30,000-cell tile it came within 3 GB of the machine's memory.

Larger tiles amortise the per-tile overhead, which is setup and the sigma
search. At 16 workers the section estimate falls from 224 to 154 min.

**The whole section** was then fitted with 16 workers and
`tileGrid(6L, 4L)`: 24 tiles of 29,129-29,130 cells. It took 2 h 37 min
of wall time, close to the 154-min estimate, and RCTD took 137 min of
that. The largest single process reached 22.3 GB, the parent holding the
section. Nothing swapped. The fit and its provenance are in
`../make-xzbreast5k-result.md`.
