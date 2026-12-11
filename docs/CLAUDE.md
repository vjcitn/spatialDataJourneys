# spatialDataJourneys — working context

R/Bioconductor package for reference-based cell typing of single-cell
resolution spatial transcriptomics. Author: Vince Carey (vjcitn).
Started 2026-12-10. Version 0.0.1, pre-first-build.

## Design constraints, already decided — do not relitigate

- **Zero new S4 classes.** A reference is a plain
  `SummarizedExperiment`; a result is a plain `SpatialExperiment`;
  parameter objects are S3 lists. Validity lives in entry-point
  assertions (`R/assert.R`), not in `setValidity`. If a class seems
  necessary, say why rather than adding one.
- **One provenance mechanism.** `metadata(x)$journey`, a DataFrame
  appended by `.step()` in `R/journey.R`. Every exported function that
  changes an object calls `.step()` exactly once, where its decisions
  are known. Nothing else records provenance.
- **Deconvolution weights live in a `colData` matrix column**, not a
  slot, so subsetting is inherited from `SpatialExperiment` and no `[`
  method is needed. Keep it that way.
- RCTD and SPLIT are in `Suggests`, not `Imports`: SPLIT is GitHub-only.
  Runtime availability is checked by `.needPkg()` /
  `.needSpacexrFork()`.

## R style for this package

- Preallocate to the known size and fill by index (`vector("list", n)`,
  `numeric(n)`). Never grow with [`c()`](https://rdrr.io/r/base/c.html)
  in a loop or append to a list.
- **`out[[i]] <- NULL` DELETES a list element.** This caused a real bug
  in `formals_defaults()`: every default after the first `NULL` shifted
  one position. Use `out[i] <- list(value)` when the value may be
  `NULL`.
- Never use UMAP. PCA for embedding views.
- Avoid per-gene row extraction from a `dgCMatrix` in a loop: column
  compression makes one row extraction cost a scan of all non-zeros.
  Aggregate with a sparse indicator product instead — see
  [`purificationAudit()`](https://github.com/vjcitn/spatialDataJourneys/reference/purificationAudit.md)
  in `R/qc-cells.R` for the pattern.

## Facts that cost a failed run each. Do not re-derive.

- **spacexr exists in two incompatible versions.** Only the Bioconductor
  fork is supported: `createRctd()` / `runRctd()` taking
  SummarizedExperiments. The GitHub original (dmcable/spacexr) uses
  `Reference()` / `SpatialRNA()` / `create.RCTD()` / `run.RCTD()` with a
  different argument set. Renames in the fork: `CELL_MIN_INSTANCE` →
  `ref_n_cells_min`; `doublet_mode` → `rctd_mode`; `max_cores` moved
  from `createRctd` to `runRctd`.
- **SPLIT’s `rctd_free_purify` needs `reference` as cell types in ROWS,
  genes in COLUMNS** — the transpose of what its README shows. Source of
  truth: `method_agnostic_purification.R` lines 126 and 144. The
  documented orientation fails with “Reference and deconvolution cell
  types do not match”, not a dimension error.
  `referenceMeans(orientation=)` exists so this cannot be got wrong
  silently.
- **Xenium intrinsic coordinates are already microns.** The single scale
  transform to `"global"` is 4.706 = 1/0.2125, the reciprocal of the
  pixel size, so `"global"` is image pixels. Do not call
  [`transform()`](https://rdrr.io/r/base/transform.html). `CTunit()`
  returns the NGFF placeholder `"unit"` and is no guide.
- **A Zarr table’s assay often arrives unnamed**, so
  `assay(x, "counts")` fails until it is named. Handled in
  [`asSpatialExperiment()`](https://github.com/vjcitn/spatialDataJourneys/reference/asSpatialExperiment.md).
- **spatialdataR 1.0.0 has no write path.** `setTable()` adds a table to
  an in-memory `SpatialData`; persisting to Zarr would need
  Rarr/ZarrArray plus anndataR by hand. Treat that as a separate
  project. Vince is a co-author of spatialdataR.
- **An SCTransform’d Seurat object’s `data` layer may BE the counts** —
  `NormalizeData` was never run on the RNA assay. Inverting a
  normalisation that never happened gives values around e^42 and passes
  every downstream check.
  [`seuratToReference()`](https://github.com/vjcitn/spatialDataJourneys/reference/seuratToReference.md)
  detects rather than assumes.
- **A multi-platform reference is legitimately non-integer**
  (plate-based constituents carry estimated counts). Hence
  `require_int = FALSE`. Do not add an integrality assertion stricter
  than RCTD’s own.
- **`max_cores = 2`**: memory scales with cells per fork, not fork
  count. Eight workers on ~10,000-cell tiles reached 25 GB resident on a
  32 GB machine and thrashed; two peaked at 2 GB, 2.6 min/tile, ~75 min
  total for 24 tiles over 235,099 cells.
- **`ref_UMI_min` has no safe default.** A reference restricted to a
  targeted panel has per-cell totals 10–20x smaller than its
  whole-transcriptome totals (median 80 vs 1518 in the case at hand), so
  a threshold tuned for the latter destroys it. `createRctd` also
  enforces an undocumented floor of ~12 cells per type independent of
  `ref_n_cells_min` — exposed as `hard_floor` in
  [`validateReference()`](https://github.com/vjcitn/spatialDataJourneys/reference/validateReference.md),
  which is an empirical observation and may be version-dependent.
- **RCTD reports `sigma` on stdout or stderr depending on build, never
  in the returned object.** `.runWithSigma()` captures both streams.

## State of the code

All files parse and all definitions load. 39 assertions pass in
`test-tiles.R` and `test-params.R`.

**Not executed anywhere yet:** everything that needs
`SummarizedExperiment` or `SpatialExperiment` — `cellTypeReference`,
`seuratToReference`, `referenceMeans`, `validateReference`,
`auditPanelCoverage`, `rctdSplitTiled`, `panelQC`,
`ambientGradedEnrichment`, `purificationAudit`, `cellTypeQC`. They were
written and reviewed but the sandbox they were written in could not
reach Bioconductor. **First task on a real machine: `R CMD build`,
`R CMD check`, and run `tests/testthat/test-reference.R`** (6 tests,
written against the SE-dependent paths). Expect bugs; nothing here has
met a real object.

Then the end-to-end check is reproducing the prior manual run: `XZARR`
store, `FullAtlas_3k_Geosketch.rds` reference, `CellType1` labels,
`Endocrine` dropped, `ref_UMI_min = 25`, `ref_n_cells_min = 10`, 6x4
tiles. Expected: 217,244 of 235,099 cells fitted, 25,043 rejected,
177,915 singlet; Epithelium 89,322 / Fibroblast 55,581 / Myeloid 29,023
/ T.Cells 14,899 / Plasma 10,600 / B.Cells 10,210 / Endothelium 7,609.
SPLIT retains 79.8% of counts, preserves 368 of 375 genes exactly in
their own type and destroys 7 (CCR4, IFNL1, ARG1, IL12B, IL4, IL5,
CEACAM8).

## Open items

- Replace the 3,000-cell geosketch reference with the full PDAC atlas
  from `github.com/rmoffitt/scOh`. The sketch has 16 plasma cells, no
  DC/NK/ granulocyte classes, and undifferentiated Myeloid.
- No `man/` yet — run roxygen2. NAMESPACE is currently hand-written and
  consistent with the roxygen blocks; roxygenise will regenerate it.
- No vignette build has been attempted
  (`vignettes/spatialDataJourneys.Rmd`, all chunks `eval = FALSE`).
- `git init` has not been run.

See `NOTES-pdac-section.md` for the sample-specific findings that
motivated the QC functions, including the CEACAM8 cross-reactivity
characterization.
