# Recover a reference from a Seurat object

An `SCTransform`'d object usually never had `NormalizeData` run on its
RNA assay, so its `data` layer may simply *be* the raw counts. Inverting
a normalisation that never happened produces values around `e^42`, which
then passes every downstream check until the fit is nonsense. This
function detects which case holds instead of assuming, and records the
finding in the journey.

## Usage

``` r
seuratToReference(
  x,
  labelCol,
  drop_types = character(),
  notes = character(),
  assay = "RNA",
  log_max = 30,
  verbose = TRUE
)
```

## Arguments

- x:

  a Seurat object, or a path to an `.rds` holding one.

- labelCol:

  column of the object's metadata holding cell types. An object often
  carries several candidates at different granularities; naming the
  wrong one is silent, so it is required.

- drop_types, notes:

  passed to
  [`cellTypeReference`](https://github.com/vjcitn/spatialDataJourneys/reference/cellTypeReference.md).

- assay:

  Seurat assay to read.

- log_max:

  maximum value above which a `data` layer is taken to be on a count
  scale rather than log-normalised.

- verbose:

  report each decision as it is made.

## Value

A reference as built by
[`cellTypeReference`](https://github.com/vjcitn/spatialDataJourneys/reference/cellTypeReference.md),
with a `fidelity` entry in its journey: the median ratio of recovered
per-cell totals to `nCount_RNA`, which should be near 1.

## Details

The `counts` layer is preferred when populated, whether or not its
values are integers. Otherwise the `data` layer is classified by its
maximum: above `log_max` it is on a count scale and is used as-is;
below, it is log-normalised and is inverted using `nCount_RNA`.

Only SeuratObject is needed, not Seurat, even when the object holds an
`SCTAssay` (a class defined in Seurat): the layers are read from the
named assay alone.
