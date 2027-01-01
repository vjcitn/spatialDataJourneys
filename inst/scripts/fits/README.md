# Whole-section fits

## `her2pos-rctd.R`: HER2+ Rep1 or Rep2, three references

`SDJ_SECTION` chooses the section: `her2pos` (Rep1, `her2posStore()`,
167,780 cells) or `her2posRep2` (Rep2). Until 2027-01-01 the script was
`her2pos-rep2-rctd.R` and fitted only Rep2; Rep1 had been fitted on
2026-12-18 by a script outside the repo with the same settings. A refit
of Rep1 with this script, so that both sections' results come from the
same code and version, is pending. The Rep2 run is described below.

RCTD + SPLIT on the whole HER2+ Xenium Rep2 section (`her2posRep2Store()`,
118,752 cells, the same 313-gene panel as Rep1) with the three references
fitted to Rep1: Flex (17 types), Wu `celltype_major` (9) and Wu
`celltype_minor` (29). The settings are Rep1's: 5x4 tiles,
`ref_UMI_min = 25`, `splitParams()` defaults, `set.seed(20261218)` before
each reference.

The references are `ref_her2pos_flex.rds` (182 MB) and
`ref_wu_major_minor.rds` (405 MB), built by
`../references/build_breast_refs.R` and fetched from OSN by
`her2posFlexReference()` and `wuReference()` on first use. The Wu file
holds both label levels, and the script fits `wu` and `wu_minor` from it
by setting `labelCol`. Their counts and labels are identical to the files
the Rep1 fits used. `SDJ_REF_DIR` may name a directory of local copies
instead (same MD5s). From an empty directory:

```sh
SDJ_SECTION=her2posRep2 SDJ_CORES=8 /usr/bin/time -v \
    Rscript her2pos-rctd.R > her2posRep2_rctd.log 2>&1
```

Collect `<section>_<ref>_<version>.rds`, the `_session.txt` files,
`<section>_rctd_summary.tsv` and the log. The `cache_<section>_<ref>/`
directories (before the rename, `cache_<ref>/`) are only for resuming: rerun the same command in the same
directory and fitted tiles and SPLIT are read back, not refitted.

Before 0.0.33 the script could fit and then fail at `saveRDS()` ("This
SingleCellExperiment object contains out-of-memory data"): where
spatialdataR reads the counts as a Zarr-backed DelayedArray, the result
kept it. `rctdSplitTiled()` now returns its assays and reducedDims in
memory. After such a failure, update the package and rerun; the cache
makes the rerun take minutes.

Expected time, scaled from Rep1 by cell count (71%) on a Mac at
`max_cores = 2`: about 50 min each for Flex and Wu major and 2.5-3 h for
Wu minor. Memory on Rep1 was under 6 GB per fit.

### Results (2027-01-01)

Run on the Linux machine (exouser) with `SDJ_CORES=8`, spatialDataJourneys
0.0.34, spatialdataR from GitHub `HelenaLC/spatialdataR` devel `5d68fd0`
(which reads the counts out of memory, a `DelayedMatrix` over a
`CSC_ZarrSparseMatrixSeed`; see `inst/ADRs/result-serialization.md`).
The first run (2026-12-30; its log does not record the package version,
0.0.30 or later since it used the reference getters) fitted Flex in
1 h 6 min of wall time and failed at `saveRDS()`; the rerun resumed Flex from `cache_flex/` in 0.4 min and
fitted the others. Rerun: 3 h 22 min wall time, peak memory 6.6 GB,
exit status 0.

| Reference | Time (min) | Fitted | Singlet | Doublet certain | Doublet uncertain | Reject | SPLIT: cells purified, counts retained |
|---|---|---|---|---|---|---|---|
| Flex | 66 (first run, wall time) | 116,514 | 77,771 | 18,268 | 8,159 | 12,316 | 96,039, 86.4% |
| Wu major | 67.7 | 116,514 | 60,967 | 46,284 | 8,193 | 1,070 | 107,251, 82.2% |
| Wu minor | 133.4 | 116,514 | 32,429 | 26,323 | 33,764 | 23,998 | 58,752, 81.9% |

All three: 116,514 of 118,752 cells fitted, 2,238 rejected for depth.
Per-tile runRctd took 2-4 min for Flex and Wu major and 5-7.5 min for Wu
minor, at 8 workers on tiles of about 5,940 cells. The only warnings are
the reference downsampling: two Wu types exceed 10,000 cells (31,503 and
16,590), so `createRctd` draws 10,000 of each in each of the 20 tiles
(`rctdParams(downsample = "once")` would draw once; not used, to match
Rep1). Each result holds its assays (`X`, `purified`) in memory.

**Against Rep1** (same references and settings; Rep1's results are
`result_<ref>.rds` from `run_rctd.R`). Spot classes, % of fitted cells,
Rep1 → Rep2:

| Reference | Singlet | Doublet certain | Doublet uncertain | Reject |
|---|---|---|---|---|
| Flex | 64.0 → 66.7 | 14.1 → 15.7 | 7.1 → 7.0 | 14.8 → 10.6 |
| Wu major | 57.0 → 52.3 | 35.6 → 39.7 | 6.2 → 7.0 | 1.3 → 0.9 |
| Wu minor | 28.6 → 27.8 | 19.4 → 22.6 | 26.8 → 29.0 | 25.2 → 20.6 |

Shares of `first_type` over fitted cells correlate 0.97 (Flex), 0.94
(Wu major) and 0.93 (Wu minor) between the sections. Immune, endothelial
and myoepithelial shares agree mostly within 0.5 percentage points. The
one consistent difference is more stroma and less tumour in Rep2, under
all three references:

| Reference | Stroma, % | Tumour, % |
|---|---|---|
| Flex | Stromal 25.1 → 32.5 | Invasive Tumor 12.7 → 8.8; Prolif Invasive Tumor 4.9 → 3.3; DCIS 2 7.9 → 6.1 |
| Wu major | CAFs 22.5 → 30.4 | Cancer Epithelial 40.8 → 31.5 |
| Wu minor | CAFs MSC iCAF-like 11.9 → 18.5 | Cancer Cycling 12.8 → 8.3; Cancer Her2 SC 14.4 → 11.2 |

Since three independently built references agree, this reads as a
difference in section composition (Rep2 has 118,752 cells against
Rep1's ~168,000) rather than in the fit.
Median per-tile sigma is a little higher on Rep2: 0.55 → 0.64 (Flex),
0.585 → 0.625 (Wu major), 0.475 → 0.52 (Wu minor).

**Where Rep2's extra stroma comes from** (`stroma_share.R`, 2027-01-01;
`SDJ_REP1_DIR` names the Rep1 results). The field is cut into 100 µm
windows. Each window gets an epithelial fraction e = epi / (epi + fib)
from raw counts of 7 epithelial markers (EPCAM, KRT7, KRT8, ERBB2, CDH1,
ELF3, CLDN4) and 8 fibroblast markers (LUM, POSTN, PDGFRA, SFRP4, FBLN1,
MMP2, CCDC80, MEDAG), so it uses no RCTD output. The difference in
stromal share splits exactly into composition (the shares of cells in
each e class change) and within-class (the stromal share inside a class
changes), each weighted by the two sections' average:

| Reference | Stromal share | Difference, pp | Composition | Within-class |
|---|---|---|---|---|
| Flex (Stromal) | 25.1 → 32.5 | +7.4 | +5.8 | +1.6 |
| Wu major (CAFs) | 22.5 → 30.4 | +8.0 | +6.0 | +2.0 |
| Wu minor (iCAF-like) | 11.9 → 18.5 | +6.5 | +3.7 | +2.8 |

With 200 µm windows the split is nearly the same (Flex +6.1 and +1.3).
Cells in fibroblast-only windows (e < 0.1) are 16.0% of Rep2 against
5.9% of Rep1, and those in epithelium-dominated windows (e ≥ 0.9) 19.6%
against 27.5%. In the same kind of tissue the calls mostly agree within
1-2 pp; the largest within-class part is in the fibroblast-only windows
(Flex 54.6% → 63.3% stromal). Wu minor's larger within-class part is
partly a shift between its two CAF types: summed, CAFs go 24.4% → 32.1%,
like the other references.

The stroma-dominated lower part of the Rep2 view explains only about a
third of the difference. By thirds of the 7.5 × 5.5 mm field along y
(Flex; the sections are not registered, so a third is a position in the
field, not matched anatomy):

| Third | Rep1 cells | Rep2 cells | Rep2 cells / mm² of field | Rep2 stromal |
|---|---|---|---|---|
| top | 57,980 | 63,533 | 4,628 | 26.7% |
| middle | 63,448 | 41,474 | 3,021 | 35.0% |
| bottom | 42,427 | 11,507 | 838 | 56.0% |

Rep2's bottom third is sparse (Rep1's holds 3,091 cells / mm²) and
carries 6,443 of its 37,915 stromal calls. Without it Rep2's stromal
share is still 30.0%, so the bottom third accounts for about 2.5 of the
7.4 pp. The rest is spread over the section: Rep2's top third already
has 15.5% of its cells in fibroblast-only windows, Rep1's none. The
sparse bottom third also accounts for most of Rep2's lower cell count.
e is a marker ratio, not a pathology annotation.

The results (`her2posRep2_<ref>_0.0.34.rds`, 52, 52 and 67 MB) are on OSN
since 2027-01-01, returned by `fitResult("her2posRep2", "flex")`,
`fitResult("her2posRep2", "wu")` and `fitResult("her2posRep2", "wu_minor")`
(0.0.35; `listResults()` lists them). The logs, session files and summary
are not on OSN.
