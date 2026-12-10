# spatialDataJourneys 0.0.1

First version. Six functions for the recurring sequence -- read, reference,
validate, fit, purify, audit -- and one provenance mechanism shared by all
of them.

Defaults that differ from the underlying tools, each for a measured reason:

* `rctdParams(require_int = FALSE)`: a multi-platform reference carries
  estimated, non-integer counts from its plate-based constituents.
* `rctdParams(max_cores = 2L)`: memory scales with cells per worker, not
  with worker count.
* `splitParams(remove_residual_contamination = TRUE)`: with it `FALSE`,
  purification does not clean singlet cells at all.
* `asSpatialExperiment(space = "intrinsic")`, with `"global"` refused: the
  store's transformation converts microns to image pixels.
