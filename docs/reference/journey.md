# Provenance log carried by objects this package produces

A journey is the record of operations that produced an object: one row
per step, with the time, the function responsible, and a compact
rendering of the decisions that step made. It is stored in
`metadata(x)$journey` so that it survives subsetting and is written out
with the object.

## Usage

``` r
journey(x)
```

## Arguments

- x:

  an object with `metadata`, typically a SummarizedExperiment or
  SpatialExperiment.

## Value

A `DataFrame` with columns `time`, `step` and `detail`, or `NULL` when
the object carries no journey.

## Examples

``` r
m <- matrix(rpois(60, 3), 10, 6,
            dimnames = list(paste0("g", 1:10), paste0("c", 1:6)))
ref <- cellTypeReference(m, rep(c("A", "B"), each = 3), source = "toy")
journey(ref)
#> DataFrame with 1 row and 3 columns
#>                     time              step                 detail
#>              <character>       <character>            <character>
#> 1 2026-12-11T16:37:43-.. cellTypeReference source=toy; derivati..
```
