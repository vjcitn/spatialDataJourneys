# spatialData Journeys

## What this package is for

“Journeys” are computations interwoven with interpretations.

This package collects a few examples of spatial omics experiments and
works through some generic and idiosyncratic tasks.

In general, we will work from a Zarr store as can be consumed by the
Bioconductor spatialdataR package.

An example journey has steps

1.  read the store into a `SpatialExperiment`, in the right coordinate
    space
2.  assemble a reference, bind relevant metadata
3.  check the reference against the panel *before* fitting
4.  deconvolve over tiles allowing for restarts and assess quality of
    type assertion
5.  “purify” by eliminating evidently spurious attributions
6.  audit the result at the molecule level, then at the cell level

Every step appends to one provenance log, the `journey`, carried in
`metadata()`. There are no new classes: a reference is a
`SummarizedExperiment`, a result is a `SpatialExperiment`, and the
conventions each function needs are asserted at its entry.
