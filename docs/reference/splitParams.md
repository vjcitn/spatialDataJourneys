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

  spot classes to purify. Restricting to confidently classified cells
  avoids the warning raised when weights do not sum to one; `NULL`
  purifies everything that was fitted.

- belonging_threshold:

  passed through when non-`NULL`.

- extra:

  further arguments for `rctd_free_purify`, as a list.

## Value

An `sdjParams` list.
