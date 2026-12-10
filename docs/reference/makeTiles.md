# Apply a tile specification to coordinates

Apply a tile specification to coordinates

## Usage

``` r
makeTiles(coords, spec)
```

## Arguments

- coords:

  two-column matrix of coordinates, one row per cell.

- spec:

  a specification from
  [`tileGrid`](https://github.com/vjcitn/spatialDataJourneys/reference/tileGrid.md),
  [`tileSize`](https://github.com/vjcitn/spatialDataJourneys/reference/tileSize.md)
  or
  [`tilePartition`](https://github.com/vjcitn/spatialDataJourneys/reference/tilePartition.md).

## Value

A named list of integer index vectors into the rows of `coords`. Empty
tiles are dropped.
