# Parameters for SPLIT purification

`remove_residual_contamination = TRUE` is the default on evidence: with
it `FALSE`, purification does not clean singlets at all – cross-type
contamination measured in singlet cells was unchanged to three decimal
places – and its apparent removal came entirely from doublets. With it
`TRUE`, contamination in singlets goes to exactly zero while genes that
are genuine in their own cell type are preserved bit-identically.

## Usage

``` r
splitParams(
  run = TRUE,
  remove_residual_contamination = TRUE,
  cell_classes = c("singlet", "doublet_certain"),
  belonging_threshold = NULL,
  extra = list()
)
```

## Arguments

- run:

  whether to purify at all. `FALSE` returns the deconvolution result
  without a `purified` assay.

- remove_residual_contamination:

  see above.

- cell_classes:

  spot classes to purify, from RCTD's `"singlet"`, `"doublet_certain"`,
  `"doublet_uncertain"` and `"reject"`. The default purifies only cells
  whose composition RCTD is confident of. Add `"doublet_uncertain"` to
  purify those too, accepting that their second type, and so what is
  subtracted, may be wrong. `"reject"` cells have all-zero weights, and
  SPLIT empties rather than purifies them (0.3% of counts kept on the
  PDAC section), so including them, or passing `NULL` for every fitted
  cell, is rarely wanted. Cells outside these classes keep raw counts,
  with `split_applied = FALSE`.

- belonging_threshold:

  passed through when non-`NULL`.

- extra:

  further arguments for `rctd_free_purify`, as a list.

## Value

An `sdjParams` list.

## Details

**Weight sums.** SPLIT 0.3.0 warns "Some deconvolution weights do not
sum to 1." whenever any row sum differs from 1 at all
(`method_agnostic_purification.R`, line 186), so floating-point rounding
of order `1e-16` triggers it on a few hundred cells of a typical
section.
[`rctdSplitTiled`](https://github.com/vjcitn/spatialDataJourneys/reference/rctdSplitTiled.md)
checks the weights it passes with tolerance `sqrt(.Machine$double.eps)`.
If no cell exceeds it, SPLIT's warning, and only that warning, is
muffled. If any does, the package warns with the count and largest
deviation, and SPLIT's own warning is let through as well. The count is
recorded in the journey.
