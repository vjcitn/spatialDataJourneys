# Tile a section by a supplied partition

Tile a section by a supplied partition

## Usage

``` r
tilePartition(f)
```

## Arguments

- f:

  a factor or vector, one element per cell, naming each cell's tile.
  Useful when tiles should follow annotated regions rather than
  geometry.

## Value

A tile specification for
[`makeTiles`](https://github.com/vjcitn/spatialDataJourneys/reference/makeTiles.md).
