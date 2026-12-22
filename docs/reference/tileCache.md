# Where tile results are cached, and whether to resume

Each tile is written with write-then-rename, so a process killed
mid-write cannot leave a truncated file that the resume logic would
mistake for a finished tile.

## Usage

``` r
tileCache(dir = "sdj_cache", resume = TRUE)
```

## Arguments

- dir:

  directory for caches and per-tile results.

- resume:

  reuse tiles already on disk.

## Value

An `sdjParams` list.

## Details

The SPLIT result is cached under a name derived from a digest of
everything passed to SPLIT – counts, weights, reference means, primary
types and
[`splitParams`](https://github.com/vjcitn/spatialDataJourneys/reference/splitParams.md)
– so changing any of them computes a new entry rather than returning a
stale one; the entry name is in the journey. Likewise the tile grid,
per-tile RCTD fits and pooled fit are kept in a subdirectory
`rctd_<digest>` named by a digest of the section's counts and
coordinates, the reference counts and labels, the tiling and
[`rctdParams`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdParams.md),
so one cache directory can hold fits of several configurations and a
changed input never resumes a stale fit. The entry name is in the
journey. The cache is for resuming work; to share a result, save the
returned object.

Caches written before 0.0.4 kept the RCTD fit at the top of `dir`, found
by name alone. They are not used, and a warning says which subdirectory
to move them into if they were made from the same inputs.
