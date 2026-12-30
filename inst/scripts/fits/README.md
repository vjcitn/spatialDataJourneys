# Whole-section fits

## `her2pos-rep2-rctd.R`: HER2+ Rep2, three references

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
SDJ_CORES=8 /usr/bin/time -v \
    Rscript her2pos-rep2-rctd.R > rep2_rctd.log 2>&1
```

Collect `her2posRep2_<ref>_<version>.rds`, the `_session.txt` files,
`her2posRep2_rctd_summary.tsv` and the log. The `cache_<ref>/`
directories are only for resuming: rerun the same command in the same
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
