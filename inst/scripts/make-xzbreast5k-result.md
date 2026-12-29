# Provenance of the result `xzbreast5k_wu_major_0.0.20.rds`

`xzbreast5k_wu_major_0.0.20.rds` is the object `rctdSplitTiled()`
returned for the whole Xenium Prime 5K breast section (`xzbreast5kStore()`,
699,110 cells, 5,101 genes). The reference was Wu et al. (2021)
`celltype_major`, restricted to the panel. It is not distributed with the
package.

## Distribution

On the Open Storage Network, beside the store, where downloads carry no
egress charge. `xzbreast5kResult()` and `xzbreast5kReference()` retrieve
the result and the reference into the BiocFileCache, checking MD5s.

- <https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/xzbreast5k_wu_major_0.0.20.rds>
- <https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/xzbreast5k_wu_major_0.0.20_session.txt>,
  the R session that wrote it
- <https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/ref_wu_5k.rds>,
  the reference it was fitted against

| file | size | MD5 |
|---|---:|---|
| `xzbreast5k_wu_major_0.0.20.rds` | 205,973,309 bytes | `8361a4acfc9738c6e0f9a6a364fd78cc` |
| `xzbreast5k_wu_major_0.0.20_session.txt` | 4,187 bytes | `5774e733c01899e7521a5802859667fe` |
| `ref_wu_5k.rds` | 84,226,372 bytes | `da0945b0172e76621c6d426f70f55b09` |

Uploaded 2026-12-29. These were single-part uploads, so OSN's `ETag` is
the MD5. All three ETags match the table, and so do fresh downloads.
There is no `x-amz-meta-md5chksum` on these objects.

The version in the file name is the package version that wrote it. A
result made by a later version, or with another reference, goes under a
new name; this one is not overwritten.

## The reference

`references/build_wu_5k.R` builds it from GEO GSE176078 (Wu et al. 2021,
Nat Genet; 26 tumours, 3' Chromium; 29,733 genes × 100,064 cells) and the
XZBREAST5K panel. It ran on 2026-12-28 under spatialDataJourneys 0.0.7
and org.Hs.eg.db 3.24.6, in 1 min 24 s. Nothing in it is stochastic.

Wu's matrix uses older gene symbols than the panel. 105 Wu symbols are
renamed to the panel's where both resolve, one to one, to the same Entrez
gene. Of the 5,101 panel genes, 4,916 match as they stand and 105 after
renaming. One rename is ambiguous (SEPTIN4) and 79 genes are absent from
Wu. That leaves 5,021 genes, the 80 left out being "panel genes absent
from the reference" in the fit log. The script writes `wu_5k_renames.csv`
with the status of every panel gene. Over the panel genes the median
total per reference cell is 489, against 3,573 over the whole
transcriptome.

At `ref_UMI_min = 25`, 100,054 of the 100,064 cells remain and the
smallest of the 9 types is B-cells, with 3,203 cells. RCTD then caps each
type at 10,000 cells, so it uses 60,351. Only two types are over the cap:
T-cells (35,214) and Cancer Epithelial (24,489).

## The fit

Machine: Jetstream2, 32 AMD EPYC-Milan vCPUs, 125.8 GB, Ubuntu, R's
reference BLAS. Package versions: spatialDataJourneys 0.0.20, spacexr
1.6.0 (Bioconductor fork), SPLIT 0.3.0, spatialdataR 1.1.0, BiocParallel
1.48.1, SingleCellExperiment 1.36.0. Full session:
`xzbreast5k_wu_major_0.0.20_session.txt`. The script, `fit5k.R`:

```r
need <- function(v) { x <- Sys.getenv(v); if (!nzchar(x)) stop(v, " is not set"); x }
options(error = function() quit(save = "no", status = 1L))
suppressPackageStartupMessages({ library(spatialDataJourneys); library(spatialdataR) })
cores <- as.integer(need("SDJ_CORES"))
x   <- table(readSpatialData(xzbreast5kStore(), images = FALSE, labels = FALSE,
                             shapes = FALSE, points = FALSE))
ref <- readRDS(need("SDJ_REF"))
print(validateReference(ref, rownames(x), rctdParams(ref_UMI_min = 25)))
set.seed(20261228)
res <- rctdSplitTiled(x, ref, tiles = tileGrid(6L, 4L),
                      rctd = rctdParams(ref_UMI_min = 25, max_cores = cores),
                      split = splitParams(), cache = tileCache("cache"))
saveRDS(res, sprintf("xzbreast5k_wu_major_%s.rds",
                     packageVersion("spatialDataJourneys")))
writeLines(capture.output(sessionInfo()), "session.txt")
```

run as

```sh
SDJ_REF=ref_wu_5k.rds SDJ_CORES=16 /usr/bin/time -v Rscript fit5k.R
```

It ran from 23:00 on 2026-12-28 to 01:36 on 2026-12-29, in one pass with no resume:

- 2 h 37 min of wall time and a 924% CPU share;
- 137 min of RCTD over the 24 tiles, 4.4 to 8.1 min each;
- a maximum RSS of 22.3 GB for one process, the parent;
- no swapping, and exit status 0.

The timing that chose 16 workers and 30,000-cell tiles is in
`timing/README.md`.

`UMI_min` and `UMI_min_sigma` were derived from the section's depth, as
10 and 25. SPLIT's `belonging_threshold` was set automatically, to
0.2821. The tiles are 29,129-29,130 cells each, and sigma ranges from
0.59 to 0.90 across them (`metadata(res)$tiles`, read from the RCTD
object).

## What it contains

A `SingleCellExperiment`, 5,021 genes × 539,851 cells, with assays `X`
(raw) and `purified`, 27 `colData` columns and one `rctdSplitTiled` step
in `journey(res)`. Of the 699,110 cells:

| | cells |
|---|---:|
| not fitted (too shallow) | 159,259 |
| fitted | 539,851 |
| singlet | 432,179 |
| doublet_certain | 16,779 |
| doublet_uncertain | 6,085 |
| reject | 84,808 |
| purified by SPLIT (singlet, doublet_certain) | 448,958 |

SPLIT kept 83.3% of counts in the cells it purified.

`first_type` over all fitted cells: Cancer Epithelial 155,758; T-cells
90,297; Myeloid 81,372; CAFs 75,322; B-cells 61,580; Endothelial 37,942;
PVL 13,623; Normal Epithelial 12,370; Plasmablasts 11,587.

## Rejected cells

Two filters are at work. Of the 159,259 cells not fitted, 123,615 have
fewer than 10 counts over the 5,021 shared genes, below `UMI_min`. The
other 35,644 have between 10 and 34. `createRctd` drops them afterwards
(`filterPixelsAndGetVars`). It requires `pixel_count_min` counts, 10 by
default, over the tile's bulk DE genes alone, about 2,620 of the 5,021. The
cells that were fitted classed `reject` have a median of 35 counts, against
78 for singlets and 153 for certain doublets. Their median cell area is
44 µm², against 56 for singlets. Both filters follow depth, which varies
across the section. By tile, the share not fitted runs from 6% to 41%,
with a correlation of -0.83 against the tile's median depth. The share
classed `reject` runs from 8% to 15%.

## Warnings

The run ended with "There were 33 warnings". Rscript defers warnings,
and the script did not set `options(warn = 1)`, so none were printed.

**24 of them are accounted for, one per tile.** A two-tile probe on 8,000
cells of this section, under the same versions and with every warning
traced to its call, gave exactly one warning per tile, from `createRctd`
(spacexr's `maybeDownsample`):

    Reference: number of cells per cell type is 35214, larger than maximum
    allowable of 10000. Downsampling number of cells to: 10000

That downsampling is a second stochastic step, beside the sigma search.
Each tile draws its own 10,000 cells of every larger type with an unseeded
`sample()`, so each tile is fitted against a slightly different reference.
The regression DE gene counts in the log run from 1,769 to 1,780 across
tiles. Both the tile's own counts and its reference subsample enter them.
The seed set before the call makes the subsamples reproducible.

**The other 9 come from SPLIT, one per block.** On 2026-12-29 `warnsrc.R`
ran on the machine that made the fit. It reran the pooling and SPLIT on
a copy of the cache, reusing the 24 tiles, and traced each warning. Reading
the store and `validateReference()` gave none. SPLIT gave one per block, from
the Matrix package, inside `rctd_free_purify`'s block loop:

    sparse->dense coercion: allocating vector of size 1.9 GiB

8 blocks gave 1.9 GiB and the last 1.8 GiB. Each block is about 49,900
cells by 5,021 genes made dense, which at 8 bytes a value is 1.87 GiB.
This is where the run's memory peaks during SPLIT, about 14 GB. The
rerun purified the same 448,958 cells and kept 83.3% of counts, as the
saved result does.

So all 33 are accounted for, 24 + 9, and neither kind affects the
result. On a machine with much less memory than this one, the SPLIT
warning would be the one to heed.

From version 0.0.21, `rctdSplitTiled()` records the warnings itself, by
stage and tile, in `metadata(res)$warnings`.
