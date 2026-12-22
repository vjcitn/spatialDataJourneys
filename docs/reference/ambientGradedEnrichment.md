# Is an apparent enrichment explained by poor gene localisation?

Given a cell subset that looks enriched for something, tests whether its
apparent enrichment across all genes tracks how badly each gene
localises to nuclei. A strong positive association means the subset
consists of masks that over-capture ambient material, and that its
"markers" are simply the panel's leakiest genes rather than evidence of
a cell population.

## Usage

``` r
ambientGradedEnrichment(
  x,
  cells,
  localization,
  reference_cells = NULL,
  assay = NULL,
  min_n = 5000,
  method = c("spearman", "pearson")
)
```

## Arguments

- x:

  output of
  [`rctdSplitTiled`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdSplitTiled.md),
  or any SummarizedExperiment with the assay named below.

- cells:

  the suspect subset: a logical vector over `colnames(x)`, or cell
  identifiers.

- localization:

  output of
  [`panelQC`](https://github.com/vjcitn/spatialDataJourneys/reference/panelQC.md),
  or any data frame with `feature` and `mean_nd` columns.

- reference_cells:

  the comparison set; defaults to the complement of `cells`. Restrict it
  to the same region or the same called cell type when the subset is
  spatially or compositionally skewed, so that the comparison is not
  confounded by what you already know differs.

- assay:

  assay to use; by default `"counts"`, or `"X"` as in a table read from
  a SpatialData store.

- min_n:

  drop genes with fewer than this many molecules in `localization`,
  where the localisation estimate is itself noisy.

- method:

  correlation method.

## Value

A `DataFrame`, one row per gene, with `enrichment`, `log2_enrichment`
and `mean_nd`. `metadata()` carries `rho`, the association being tested,
and the group sizes.

## Details

Enrichment is computed per gene as counts per total counts, which
removes sequencing-depth differences exactly rather than approximately:
comparing per-cell means instead will report a depth gradient as
biology.
