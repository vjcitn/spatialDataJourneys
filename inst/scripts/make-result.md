# Provenance of the result `xenpanc_result_0.0.4.rds`

`xenpanc_result_0.0.4.rds` is the object `rctdSplitTiled()` returned for
the `xenpanc` vignette's section and reference. It is not distributed with
the package; `xenpancResult()` retrieves it, so that the vignette's
auditing steps can run without the fit.

## Distribution

On the Open Storage Network, beside the store and the reference, where
downloads carry no egress charge:

<https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/xenpanc_result_0.0.4.rds>

with the R session that wrote it:

<https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/xenpanc_result_0.0.4_session.txt>

| | |
|---|---|
| Size | 53,878,714 bytes |
| MD5 | `13a0a7ae9d8eeb83400c1212b36d4202` (base64 in object metadata `x-amz-meta-md5chksum`) |
| Uploaded | 2026-12-15 |

The version in the file name is the package version that wrote it. A
result made by a later version, or with a different reference, goes under
a new name; this one is not overwritten.

## How it was made

Inputs: `xenpancStore()` (MD5 `8f6f8eeb0a3b30a26c97feffba008199`; see
`make-XZARR.md`) and `xenpancReference()` (MD5
`c52879f2f65eadd0b476116218dc9d49`; see `make-reference.md`). The code is
the vignette's, chunks `read`, `ref`, `validate`, `refpca` and `fit`:

```r
library(spatialDataJourneys)
library(spatialdataR)
sd <- readSpatialData(xenpancStore(), images = FALSE, labels = FALSE,
                      shapes = FALSE, points = FALSE)
spe <- table(sd)
ref <- seuratToReference(xenpancReference(),
                         labelCol = "CellType1", drop_types = "Endocrine")
ref <- referencePCA(ref, name = "PCA")
ref <- referencePCA(ref, genes = rownames(spe), name = "PCA_panel")
set.seed(20261212)
res <- rctdSplitTiled(spe, ref,
                      tiles = tileGrid(6L, 4L),
                      rctd  = rctdParams(ref_UMI_min = 25),
                      split = splitParams(),
                      cache = tileCache("cache"))
saveRDS(res, "xenpanc_result_0.0.4.rds")
```

In two stages:

1. **The fit.** RCTD and SPLIT ran on 2026-12-14 under version 0.0.3, from
   the vignette's code as above, by a script extracted from it with
   `knitr::purl()`. The tile files are dated 17:03 to 20:21 local time;
   the per-tile `create_s + run_s` in `metadata(res)$tiles` sum to 200
   minutes, against about 75 for an earlier run of the same fit, so
   timings include machine load or sleep. The seed is taken from the script;
   the object does not record it. Peak resident memory was 1.9 GB.
2. **Assembly.** On 2026-12-15 the same code was re-run under version
   0.0.4 against that run's cache, which it read entirely (every tile, the
   pooled fit and the SPLIT entry `split_c23a1fd3a750`), and the object
   was saved. 0.0.4 changed only where the RCTD cache lives
   (`rctd_477cf3b6e210`); its result was checked identical, in assays,
   `colData`, `metadata(res)$tiles` and `metadata(res)$rctd_tiles`, to
   one assembled by 0.0.3 from the same cache. The journey's timestamp is
   the assembly's.

Software, from the session file: R 4.6.2 on aarch64-apple-darwin23 (macOS
27.0.1); spacexr 1.6.0 (the Bioconductor fork), SPLIT 0.3.0, spatialdataR
1.0.0, SeuratObject 5.4.0, SingleCellExperiment 1.36.0, Matrix 1.7-7.

## What it contains

A `SingleCellExperiment`, 375 genes (the panel genes shared with the
reference) by 217,244 cells (those RCTD fitted; 17,855 of the section's
235,099 were rejected for depth and are absent).

- Assays `X` (the table's counts) and `purified` (SPLIT's; cells not
  purified carry their raw counts, with `split_applied = FALSE`).
- `colData`: the table's 11 columns, then `tile`, `spot_class`,
  `first_type`, `second_type`, `split_applied`, `weights` (a cells-by-types
  matrix column), and RCTD's other per-cell outputs prefixed `rctd_`.
- `metadata`: `tiles` (per-tile cells, timings, sigma, memory),
  `rctd_tiles` (per-tile RCTD state and log), `reference_journey` and
  `journey`.

| `spot_class` | cells |
|---|---|
| singlet | 177,901 |
| reject | 25,010 |
| doublet_certain | 8,227 |
| doublet_uncertain | 6,106 |

`first_type` over all fitted cells: Epithelium 89,336, Fibroblast 55,576,
Myeloid 29,027, T.Cells 14,884, Plasma 10,600, B.Cells 10,213, Endothelium
7,608. Purified: 186,128 cells (singlet and doublet_certain), retaining
84.2% of their counts. Sigma ranged 0.53 to 0.88 over the 24 tiles, all
read from the returned RCTD object.

## Reproducibility

RCTD chooses each tile's sigma from a random sample of 1,000 cells. With
`set.seed(20261212)` before the call and the software above, a re-fit
should reproduce this object; without the seed, earlier unseeded runs of
this fit differed in 389 of 217,244 cells' `spot_class`. A re-fit with
other versions of spacexr or SPLIT has not been compared.
