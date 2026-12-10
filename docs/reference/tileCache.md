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
