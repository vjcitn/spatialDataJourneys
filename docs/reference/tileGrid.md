# Tile a section into a grid

Tile a section into a grid

## Usage

``` r
tileGrid(nx = 6L, ny = 4L, balance = c("cells", "area"))
```

## Arguments

- nx, ny:

  grid divisions along x and y.

- balance:

  `"cells"` makes tiles of equal cell count, which is what bounds peak
  memory on a section with a dense tumour mass and sparse stroma;
  `"area"` makes tiles of equal extent, which keeps spatial
  neighbourhoods uniform but lets cell counts vary several-fold.

## Value

A tile specification for
[`makeTiles`](https://github.com/vjcitn/spatialDataJourneys/reference/makeTiles.md).
