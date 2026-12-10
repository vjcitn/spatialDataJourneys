# A journey through a Xenium section

## What this package is for

A sequence of moves recurs whenever a single-cell resolution spatial
experiment is typed against an external reference. Each move has a way
of failing that the next move does not notice, and the failure surfaces
as a plausible biological result rather than as an error. This package
is that sequence, with the failures named.

The moves, in order:

1.  read the store into a `SpatialExperiment`, in the right coordinate
    space
2.  assemble a reference, bound to how it was assembled
3.  check the reference against the panel *before* fitting
4.  deconvolve over tiles, resumably
5.  purify
6.  audit the result at the molecule level, then at the cell level

Every step appends to one provenance log, the `journey`, carried in
`metadata()`. There are no new classes: a reference is a
`SummarizedExperiment`, a result is a `SpatialExperiment`, and the
conventions each function needs are asserted at its entry.

``` r

library(spatialDataJourneys)
```

## 1. The store

``` r

spe <- asSpatialExperiment("XZARR")
journey(spe)
```

Coordinates are left in their intrinsic space. For a Xenium store the
transformation to `"global"` is a scale of 4.706, which is `1 / 0.2125`
– the reciprocal of the pixel size – so `"global"` is image pixels while
the intrinsic coordinates are already microns. Applying it rescales
every distance the fit depends on, silently. `CTunit()` does not help,
since it returns the NGFF placeholder `"unit"`; the giveaway is the
scale factor itself. `space = "global"` is therefore refused rather than
warned about.

## 2. The reference

``` r

ref <- seuratToReference("FullAtlas_3k_Geosketch.rds",
                         labelCol = "CellType1", drop_types = "Endocrine")
journey(ref)
```

Two traps here. An `SCTransform`’d object usually never had
`NormalizeData` run on its RNA assay, so its `data` layer may simply
*be* the counts; inverting a normalisation that never happened gives
values around `e^42`, which passes every downstream check. And an object
often carries several label columns at different granularities –
`CellType1` and `cell_type1` were not the same thing in the reference
above – so `labelCol` has no default.

## 3. Before fitting

``` r

validateReference(ref, panel = rownames(spe))
auditPanelCoverage(ref, panel = rownames(spe))
```

`validateReference` is the cheapest insurance in the package. A
reference restricted to a targeted panel has per-cell totals one to two
orders of magnitude below its whole-transcriptome totals, so a depth
threshold chosen for the latter removes most of it. The resulting “need
a minimum of N cells for each cell type” error appears when the first
tile is fitted, which can be twenty minutes in; here it appears in
seconds, with a table of what each threshold costs.

`auditPanelCoverage` answers a different question: which cell types the
panel can distinguish at all. Types ranking lowest will still be called
– deconvolution assigns every cell to something – but their abundances
should not be interpreted.

## 4 and 5. Fit and purify

``` r

res <- rctdSplitTiled(spe, ref,
                      tiles = tileGrid(6L, 4L),
                      rctd  = rctdParams(ref_UMI_min = 25),
                      split = splitParams(),
                      cache = tileCache("cache"))
metadata(res)$tiles
```

Tiling is not an optimisation. Peak memory scales with cells per worker,
not with the number of workers: eight workers on tiles of around 10,000
cells reached 25 GB resident on a 32 GB machine and began thrashing,
while two workers peaked at 2 GB. Hence `max_cores = 2` as a default.

Each tile is written with write-then-rename and skipped on re-run, so a
multi-hour fit survives interruption. The per-tile `sigma` is captured
from both output streams, because the fitting code reports it there and
never in the returned object.

## 6. Auditing

Molecule level first, because it can disqualify a gene before any
cell-level conclusion rests on it.

``` r

pq <- panelQC("XZARR/points/transcripts/points.parquet")
metadata(pq)$control_classes
subset(pq, !is_control & nzchar(flags))
```

Two statistics here earn their place. When the negative control classes
– probe, codeword and unassigned-codeword – agree on per-feature counts,
background is decoding noise spread evenly across codewords rather than
non-specific binding to tissue. And `mean_nd`, the mean distance from a
molecule to the nearest nucleus, separates a gene whose counts land in
the cell that expressed it from one whose counts land in whatever
segmentation mask claimed the territory.

That second statistic has a matching test. Given any cell subset that
looks enriched for something, ask whether its enrichment across all
genes tracks how badly each gene localises:

``` r

ag <- ambientGradedEnrichment(res, cells = suspect, localization = pq)
metadata(ag)$rho
metadata(ag)$interpretation
```

A strong positive association means the subset consists of masks that
over-capture ambient material, and that its apparent markers are the
panel’s leakiest genes. In the section this package was written from, a
population of 6,361 cells with a coherent three-gene granulocyte
signature, elevated two- to threefold with sequencing depth controlled
exactly, returned rho = 0.57 across 299 genes – the signature was
localisation, not cell identity.

Then cell level.

``` r

cellTypeQC(res, markers = list(B.Cells = "MS4A1", Epithelium = "EPCAM",
                               T.Cells = "CD3E"))
pa <- purificationAudit(res, ref)
metadata(pa)$retained_in_own_type_bins
metadata(pa)$destroyed
```

`purificationAudit` separates two outcomes that an overall removal
fraction conflates. Counts removed from cells where a gene does not
belong is purification working; counts removed from cells where it does
belong is a gene being destroyed. Genes divide sharply rather than
continuously between the two, and the destroyed set is worth reading
directly: a gene removed everywhere is one that was never
majority-weight in any cell type, which is the signature of a probe
whose signal does not belong to the cells carrying it.
