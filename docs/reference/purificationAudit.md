# What purification did to each gene

Separates two outcomes that an overall removal fraction conflates:
counts removed from cells where a gene does not belong, which is
purification working, and counts removed from cells where it does, which
is a gene being destroyed.

## Usage

``` r
purificationAudit(x, reference, genes = NULL, min_cells = 50L)
```

## Arguments

- x:

  output of
  [`rctdSplitTiled`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdSplitTiled.md),
  with a `purified` assay.

- reference:

  the reference used for the fit; its per-type profiles determine which
  type each gene belongs to.

- genes:

  genes to audit; defaults to all shared genes.

- min_cells:

  skip a gene whose assigned type has fewer cells.

## Value

A `DataFrame` with one row per gene: `own_type`, total raw and purified
counts, overall removed fraction, `retained_in_own_type`, and the worst
contaminated other type before and after. `metadata()` carries the
overall retention and a tabulation of `retained_in_own_type`.

## Details

In practice genes divide sharply rather than continuously. A gene is
either preserved essentially exactly within its own cell type while its
contamination elsewhere goes to zero, or it is removed everywhere –
which happens when a gene is never majority-weight in any cell type, the
signature of a probe whose signal does not belong to the cells carrying
it. The `retained_in_own_type` column is what distinguishes them, and a
bimodal distribution of that column is the expected result.
