# What the panel can and cannot distinguish in a reference

For each reference cell type, reports how much of its identity survives
restriction to the measured panel: how many panel genes it expresses at
all, how many are specific to it, and how its panel-restricted depth
compares with its whole-reference depth.

## Usage

``` r
auditPanelCoverage(reference, panel, specificity_fold = 3, detect_frac = 0.1)
```

## Arguments

- reference:

  a reference from
  [`cellTypeReference`](https://github.com/vjcitn/spatialDataJourneys/reference/cellTypeReference.md).

- panel:

  genes measured by the experiment.

- specificity_fold:

  a gene counts as specific to a type when its mean fraction in that
  type exceeds this multiple of its mean fraction across the other
  types.

- detect_frac:

  a gene counts as expressed in a type when detected in at least this
  fraction of the type's cells.

## Value

A `DataFrame` with one row per cell type, ordered by number of specific
genes ascending, so the least supported types are first. `metadata()`
records the panel overlap and the genes absent from the reference.

## Details

Run this before fitting. A cell type the panel barely covers will still
be called – deconvolution assigns every cell to something – but its
calls carry little information, and the fit gives no warning. Types that
rank lowest here are the ones whose downstream abundances should not be
interpreted.
