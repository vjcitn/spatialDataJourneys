# spatialDataJourneys — working context

R/Bioconductor package for reference-based cell typing of single-cell
resolution spatial transcriptomics. Author: Vince Carey (vjcitn).
Started 2026-12-10. Version 0.0.35.

## Design constraints, already decided — do not relitigate

- **Zero new S4 classes.** A reference is a plain `SummarizedExperiment`;
  a result is the input section with columns added, in whatever class
  `table()` of the SpatialData object returned (with spatialdataR 1.0.0, a
  `SingleCellExperiment`); parameter objects are S3 lists.
  Validity lives in entry-point assertions (`R/assert.R`), not in
  `setValidity`. If a class seems necessary, say why rather than adding one.
- **One provenance mechanism.** `metadata(x)$journey`, a DataFrame appended
  by `.step()` in `R/journey.R`. Every exported function that changes an
  object calls `.step()` exactly once, where its decisions are known.
  Nothing else records provenance.
- **Deconvolution weights live in a `colData` matrix column**, not a slot,
  so subsetting is inherited from the container class and no `[` method is
  needed. Keep it that way.
- RCTD and SPLIT are in `Suggests`, not `Imports`: SPLIT is GitHub-only.
  Runtime availability is checked by `.needPkg()` / `.needSpacexrFork()`.

## R style for this package

- Preallocate to the known size and fill by index (`vector("list", n)`,
  `numeric(n)`). Never grow with `c()` in a loop or append to a list.
- **`out[[i]] <- NULL` DELETES a list element.** This caused a real bug in
  `formals_defaults()`: every default after the first `NULL` shifted one
  position. Use `out[i] <- list(value)` when the value may be `NULL`.
- Never use UMAP. PCA for embedding views.
- **Every exported function has an `@examples` that runs**, unless that is
  truly impractical: a fit that takes many minutes. Then say why in a
  comment beside the `\donttest{}` and point to a vignette or script where
  it runs. **Large downloads are never `\dontrun{}`**: wrap the example in
  `if (resourceCached("<getter>")) { }`. With the file cached it runs; without,
  it gives only the message "use <getter>() to populate cache before running
  this example; download will be <size> GB." (a message, no warning, no
  download, no cache created). The getters' URLs, MD5s and sizes live in
  one table, `.osnResources` in `R/store.R`; a new getter is a row there
  plus `.osnGet("<name>", bfc, force)`. Guard packages from Suggests with
  `requireNamespace()`, use small or shipped data, print what matters
  explicitly (inside `if { }` only the last value prints), and run each
  example before committing.
- Avoid per-gene row extraction from a `dgCMatrix` in a loop: column
  compression makes one row extraction cost a scan of all non-zeros.
  Aggregate with a sparse indicator product instead — see
  `purificationAudit()` in `R/qc-cells.R` for the pattern.

## Facts that cost a failed run each. Do not re-derive.

- **spacexr exists in two incompatible versions.** Only the Bioconductor
  fork is supported: `createRctd()` / `runRctd()` taking
  SummarizedExperiments. The GitHub original (dmcable/spacexr) uses
  `Reference()` / `SpatialRNA()` / `create.RCTD()` / `run.RCTD()` with a
  different argument set. Renames in the fork: `CELL_MIN_INSTANCE` →
  `ref_n_cells_min`; `doublet_mode` → `rctd_mode`; `max_cores` moved from
  `createRctd` to `runRctd`.
- **SPLIT's `rctd_free_purify` needs `reference` as cell types in ROWS,
  genes in COLUMNS** — the transpose of what its README shows. Source of
  truth: `method_agnostic_purification.R` lines 126 and 144. The documented
  orientation fails with "Reference and deconvolution cell types do not
  match", not a dimension error. `referenceMeans(orientation=)` exists so
  this cannot be got wrong silently.
- **Xenium intrinsic coordinates are already microns.** The single scale
  transform to `"global"` is 4.706 = 1/0.2125, the reciprocal of the pixel
  size, so `"global"` is image pixels. Do not call `transform()`.
  `CTunit()` returns the NGFF placeholder `"unit"` and is no guide.
- **The section is `table(sd)` itself, never coerced.** With spatialdataR
  1.0.0 it is a `SingleCellExperiment`, not a SpatialExperiment: counts in
  assay `"X"` (named, not unnamed), coordinates in `reducedDim "spatial"`,
  11 colData columns, no control features among its 380 rows.
  `.countsName()` / `.coordsOf()` in `R/assert.R` resolve these; results
  keep the input's class (`x[g, cells]` plus columns). `asSpatialExperiment()`
  was removed on 2026-12-11 by decision — do not reintroduce a coercion step.
- **A section's counts may be out of memory.** Where spatialdataR reads
  assay `"X"` (or the coordinates) as a Zarr-backed DelayedArray, a result
  keeping it fails `saveRDS()` ("contains out-of-memory data"); a 66-min
  Rep2 fit on Linux died at its last line this way (2026-12-30). Since
  0.0.33 `rctdSplitTiled()`, and since 0.0.34 `punkstFit()`, pass their
  results through `.inMemory()`
  (`R/assert.R`), which realises any delayed assay or reducedDim
  (`rctdSplitTiled()` hands it the counts it already holds). Any new
  function returning the input plus columns should do the same.
- **spatialdataR 1.0.0 has no write path; devel does.** `writeTable(x, i)`
  (PR #301, merged 2026-12-14, needs Rarr >= 2.3.11) rewrites an EXISTING
  version-0.2 table in place via anndataR. Demonstrated 2026-12-17 with
  `inst/scripts/viz/write_calls.R` on a `cp -cR` clone of XZARR (never write into the
  cached store): 14 RCTD columns round-trip in R and Python spatialdata 0.9.
  Until HelenaLC/spatialdataR#312 is fixed: pass `i = 1` (default `NULL`
  fails); realize reducedDims first (`as.matrix`), or `obsm/spatial` is
  silently dropped and the store becomes unreadable; Python loses
  `uns["spatialdata_attrs"]`; and it deletes the old table before
  `file.rename()` from `tempdir()`, so keep stores on the same volume.
  Python needs zarr >= 3 (a venv), not the system spatialdata 0.3.
  Vince is a co-author of spatialdataR.
- **An SCTransform'd Seurat object's `data` layer may BE the counts** —
  `NormalizeData` was never run on the RNA assay. Inverting a
  normalisation that never happened gives values around e^42 and passes
  every downstream check. `seuratToReference()` detects rather than assumes.
- **A multi-platform reference is legitimately non-integer** (plate-based
  constituents carry estimated counts). Hence `require_int = FALSE`. Do not
  add an integrality assertion stricter than RCTD's own.
- **Two caches, two purposes.** `tileCache()` is for resuming work: since
  0.0.4 the RCTD fit lives in `<dir>/rctd_<digest>` keyed on its inputs,
  and SPLIT in `split_<digest>.rds`. Sharing a result means publishing the
  returned object (`xenpancResult()`, `inst/scripts/make-result.md`), never
  the cache directory, whose layout is internal.
- **`max_cores = 2`**: memory scales with cells per fork, not fork count.
  Eight workers on ~10,000-cell tiles reached 25 GB resident on a 32 GB
  machine and thrashed; two peaked at 2 GB, 2.6 min/tile, ~75 min total for
  24 tiles over 235,099 cells.
- **`ref_UMI_min` has no safe default.** A reference restricted to a
  targeted panel has per-cell totals 10–20x smaller than its
  whole-transcriptome totals (median 80 vs 1518 in the case at hand), so a
  threshold tuned for the latter destroys it. `createRctd` also enforces an
  undocumented floor of ~12 cells per type independent of
  `ref_n_cells_min` — exposed as `hard_floor` in `validateReference()`,
  which is an empirical observation and may be version-dependent.
- **RCTD's sigma is in the returned object** at
  `metadata(rr)$internal_vars$sigma`; `.runWithSigma()` reads it there and
  cross-checks the console log, which builds print to stdout or stderr.
- **RCTD is nondeterministic**: `chooseSigmaC` draws `N_fit = 1000` cells
  with an unseeded `sample()`. Never call `set.seed()` inside package
  functions -- the user seeds before the call; document every stochastic
  step explicitly in roxygen and vignettes. Unseeded reruns: same sigma in
  9/24 tiles (0 cells changed), 0.01-0.06 apart in 15 (389 cells changed).
  A second stochastic step: when a reference type has more than 10,000
  cells, `createRctd` (`maybeDownsample`, `ref_n_cells_max`) draws 10,000
  of each type per TILE with `sample()` and warns once per tile. Tiles are
  then fitted against different reference subsets (found 2026-12-29 on
  the 5K fit with Wu, 100,064 cells). Since 0.0.23 it is an option:
  `rctdParams(downsample = "once")` draws one subsample before the first
  tile, as spacexr does (filter by `ref_UMI_min`, then `sample()` per
  type in level order), caches it in the fit's cache entry with
  `.Random.seed` after the draw, and records the kept cells in
  `metadata(x)$ref_cells_kept`. The default stays `"per_tile"`, and at
  the defaults `ref_n_cells_max` / `downsample` are left out of the RCTD
  cache key (`.rctdKeyParams()`), so caches from earlier versions resume.
- **RCTD's tuning parameters are in `rctdParams()` since 0.0.24**, all
  `NULL` by default, meaning "not passed: the installed spacexr's own
  default": `confidence_threshold` (5), `doublet_threshold` (20),
  `max_multi_types` (4) and `class_df` go to `runRctd`/`createRctd`
  (class_df to createRctd), and the gene-selection and depth filters
  `gene_cutoff`, `fc_cutoff`, `gene_cutoff_reg`, `fc_cutoff_reg`,
  `gene_obs_min`, `pixel_count_min` (10), `UMI_max` to `createRctd`.
  Calls go through `.spxCall()` (by symbol; `do.call()` would inline the
  objects into every condition's call). Parameters added after caches
  existed are listed in `.rctdLaterParams` by the version that added them;
  add a new group there whenever `rctdParams()` gains one, or every cached
  fit stops resuming. A reject, in doublet mode, is a cell where neither
  type of the best-scoring pair is in every pair within
  `confidence_threshold` of it (`check_pairs_type()` in spacexr);
  `class_df` grouping turns such ambiguity into calls.
  Restoring a saved `.Random.seed` is fine and wanted: wherever recoverable
  state is cached, save `.Random.seed` with it and restore it on resume, so
  an interrupted run reproduces an uninterrupted one.
- **Lock screen sleeps this Mac** (`pmset sleep 1` on AC, display off on
  lock). Run long fits under `caffeinate -i`; `runRctd` timings include
  sleep otherwise.

## State of the code

All files parse and all definitions load. On 2026-12-28, `devtools::test()`
ran 163 expectations and all passed: `test-ontology.R` 46, `test-params.R`
42, `test-reference.R` 30, `test-store.R` 17, `test-tiles.R` 16,
`test-timing.R` 12. On 2026-12-29 `test-warnings.R` added 16 (179), and
`test-downsample.R` brought the total to 200, and the tuning parameters
(0.0.24) to 236, and `test-punkst.R` (51, needing `PUNKST`) to 287, and
`test-inmemory.R` (0.0.33-0.0.34, 19, 5 needing `PUNKST`) to 317 on
2026-12-30, all passing. With
`SDJ_CL_DB` naming a full `cl.db`, `test-ontology.R` repeats its query tests
on it (66).

The SummarizedExperiment-dependent functions, first written in a sandbox
without Bioconductor, now run: `test-reference.R` exercises them, and the
end-to-end check below has been reproduced. That check reproduces the
prior manual run: `XZARR`
store, `FullAtlas_3k_Geosketch.rds` reference, `CellType1` labels,
`Endocrine` dropped, `ref_UMI_min = 25`, `ref_n_cells_min = 10`, 6x4 tiles.
Expected: 217,244 of 235,099 cells fitted, 25,043 rejected, 177,915
singlet; `first_type` over all fitted cells (not singlets): Epithelium 89,322 / Fibroblast 55,581 / Myeloid 29,023 / T.Cells
14,899 / Plasma 10,600 / B.Cells 10,210 / Endothelium 7,609. SPLIT retains
79.8% of counts, preserves 368 of 375 genes exactly in their own type and
destroys 7 (CCR4, IFNL1, ARG1, IL12B, IL4, IL5, CEACAM8). Those SPLIT figures
purified every fitted cell; with the default
`splitParams(cell_classes = c("singlet", "doublet_certain"))` 186,093 cells
are purified and 85.4% of counts retained overall (84.3% on the purified
cells, 84.2% for the old run on the same cells). Reproduced 2026-12-12
with 0.0.3 (unseeded): within RCTD's sampling noise.

**`inst/scripts/viz/`** holds standalone scripts, not package code, that
show how each transcript entered RCTD's call on the xenpanc section
(recipe: `make-section-view.md`). The main one is `runsec.sh`
(`section_tx.R` precompute + `section_view.py`): a whole-section napari
view of the calls over the H&E, loading transcripts once zoomed in. The
others are a one-region napari view, plotly/Shiny views sharing
`txwindow.R`, and `write_calls.R`, which writes the calls into a store
copy with `writeTable()`. The hover logic lives twice:
`.tx_explain()` in `txwindow.R` and `Explainer` in `section_view.py`.
Change both together. `write_calls.R` and `section_tx.R` default to
xenpanc but take a result `.rds` (and, for `section_tx.R`, a store) for
any section, including Xenium 1.x conventions (integer `cell_id`, `-1`
unassigned). `section_view.py --palette` takes a JSON file mapping each
call to its colour. `palettes/` holds one per reference fitted to
HER2+ (Flex, Wu major, Wu minor), used for the Rep2 views (recipe in
`make-section-view.md`, 2027-01-01). Inputs come from env vars (`XENPANC_PY`,
`XENPANC_CALLS_STORE`, `XENPANC_SECTION_TX`, optional `XENPANC_HE*`,
`SDR_LIB`, `SDJ_SRC`), never paths. The Python side needs the Zarr-v3
stack in `requirements.txt`; napari 0.10 specifics (no
`scale_bar.unit`, multiscale `get_value` returns a tuple,
`viewer.camera` deprecated) are handled in `section_view.py`.
`napari_spatialdata.Interactive.add_element()` hangs; use plain napari.
`towards-generic-deconv-viz.md` (same folder) separates the RCTD-specific
parts from what would serve any labelling method, in three layers:
per-cell calls under a method prefix; per-transcript evidence, only for
profile-based methods (no invented evidence for SingleR/scANVI/Tangram);
display. It is a discussion note, not a decision: read it, and settle its
open questions with Vince, before adding a second method.
`viz/screencast/` rebuilds a 77 s 1080p video (R data structures, then a
napari tour) from real output, not a screen recording: `capture.R` runs
`cmds.txt` and saves what it printed; `section_view.py --tour DIR` (hidden
option) hands the viewer to `screencast_tour.py` for scripted moves and
frames; `compose.py` adds captions and encodes with imageio-ffmpeg (no
system ffmpeg here). Recipe: `make-screencast.md`. Rebuilt 2026-12-18 from
the committed scripts, identical output. The 28 MB MP4 is not committed:
it is the asset of GitHub release `screencast-2026-12-18` (not a package
release; tag on the remote only). Publish later videos the same way or on
OSN, never in the package.

## Open items

- Replace the 3,000-cell geosketch reference with the full PDAC atlas from
  `github.com/rmoffitt/scOh`. The sketch has 16 plasma cells, no DC/NK/
  granulocyte classes, and undifferentiated Myeloid.
- `man/` and NAMESPACE are generated by `roxygen2::roxygenise()`; edit the
  roxygen blocks, not the files.
- **Examples.** Every exported function has a running `@examples`
  (backlog of 16 cleared 2026-12-25), each under 1 s, except:
  - `rctdSplitTiled`, a ~20 s toy fit in `\donttest{}`;
  - `cachedZarrStore`, the ten OSN getters and `fitResult`, under
    `resourceCached()` (0.0.31): with the cache filled they take 1-5 s,
    `xzbreast5kStore` 14 s (reading a 699,110-cell table).
  `cellTypeQC` and `purificationAudit` start from
  `inst/extdata/toy/toy_fit.rds` (40 KB): 3 simulated types, 300 cells,
  fitted by `rctdSplitTiled()`; its calls recover the simulated types
  exactly. Rebuild it with `Rscript inst/scripts/make-toy-fit.R
  inst/extdata/toy` (seeded; cache in `tempdir()`, so no path is
  recorded). To run an example without installing: `tools::Rd2ex()`, then
  `source(print.eval = TRUE)` after `devtools::load_all()`.
- Vignettes are Quarto (`.qmd`, `VignetteEngine{quarto::html}`).
  - `spatialDataJourneys.qmd` has no code. `xenpanc.qmd` runs each chunk
    whose downloads are cached (`resourceCached()`, 0.0.32; about 50 s
    with all three cached) and otherwise shows it unrun with the
    message; the RCTD fit itself is never run (about 75 min), the
    result is read from `xenpancResult()`. Its two static PCA figures
    appear only when the chunks drawing them did not run.
  - `ontology.qmd` (started 2026-12-25) runs in full: about 9 s once
    `cl.db` is cached, evaluated only when ontoProc2 and RSQLite are
    installed. It shows the strategy on Wu minor and the HER2+ panel:
    anchors, context, markers with their sources, `in_tissue`, and
    coverage over all anchors.
  - `punkst.qmd` (2026-12-29) runs the toy fit in about 6 s when the
    punkst binary (`PUNKST`) and arrow are present, and otherwise renders
    with a note and those chunks unrun. Its HER2+ Rep1 part runs (about
    3 min) when `her2posStore()` is cached as well, and quotes the ADR's
    recorded figures, which the seeded run reproduces; update both
    together.
  - Render a vignette against a scratch install (`R CMD INSTALL -l`),
    outside the repo, so no HTML lands in `vignettes/`.
- **Multi-reference exploration: `inst/ADRs/multi-reference-design.md`
  (Proposed, under review with Vince).** Several references fitted to one
  section, read as a series of regression models, nested (Wu
  `celltype_major` within `celltype_minor`) or not (10x Flex vs Wu). It
  proposes several fits in one section object, as prefixed `colData`
  columns plus a fit schema table, together with comparison functions
  and a common-scale fit measure. It ends with 8 open questions.
  - The example is the HER2+ Xenium Rep1 section with three RCTD fits
    (Flex, Wu major, Wu minor).
  - RCTD's `rctd_min_score` is not comparable across references, since
    the gene sets, profiles and sigma differ.
  - Settle the open questions before writing any of the proposed
    functions: do not implement from the ADR as it stands.
  - New ADRs go in `inst/ADRs/`.
- **Cell Ontology context: `inst/ADRs/cell-ontology-context.md`
  (Proposed).** Maps each reference label to a Cell Ontology (CL) "anchor
  term" through ontoProc2's semantic SQL (`semsql_connect("cl")`). Also
  declares tissue (UBERON) and disease (MONDO), and optionally refines
  calls using marker evidence from the Protein Ontology (PR).
  - Decided by Vince on 2026-12-24:
    - a Shiny review app hosted in the package;
    - a separate neoplastic ontology (NCIt/MONDO to evaluate);
    - refinement optional, with the anchor term always kept;
    - PR cross-references preferred over `cl.db` synonym matching;
    - a per-cell neoplastic flag, from pathology or from reference
      "cancer" labels;
    - HER2+ as the first example;
    - the ontology releases on hand are sufficient.
  - Releases on hand, all current semantic SQL builds: CL 2026-06-08,
    PR 73.1, MONDO 2026-09-01 and NCIt 2026-03-19 (26.02d). MONDO and
    NCIt were refreshed on 2026-12-24. `semsql_connect()` updates a
    stale cache by default and archives the old copy; NCIt took 22 min
    and is 2.7 GB on disk.
  - NCIt has cell-level terms CL lacks: Neoplastic Cell (C12922),
    Malignant Cell (C12917), Cancer-Associated Fibroblast (C168534).
  - CL marker relations are mostly immune; pancreatic and mammary
    epithelial and stromal terms carry few or none.
  - In ontoProc2, `DBI::dbListTables` fails on a `SemsqlConn`; use
    `run_query(con, sql)`. The label table is `rdfs_label_statement`
    (`subject`, `value`).
  - Also decided: GO is worth exploring (CL's marker relations to GO
    complexes). Cell-surface marker evidence will come from a resource
    outside the ontologies, which supply vocabulary and hierarchy.
  - GO complexes resolve to genes through ComplexPortal subunits where
    ComplexPortal has the complex, GO annotations otherwise; positive
    relations only, most specific cited complex per CL term. On HER2+
    this gives the T cells CD3D/E/G, CD247, TRAC (Decision 11).
  - `inst/scripts/ontology/panel_pr_cl.R` (standalone) maps a panel to
    CL markers through `pr.db` (HGNC → `has_gene_template` → gene-level
    PR). HER2+: 56 of 313 genes are CL markers; xenpanc: 80 of 375;
    almost all immune. Results are in the ADR.
  - 8 open questions. Demonstration functions were approved on
    2026-12-24; the open questions still govern the final design.
  - `listReferences()` (`R/catalog.R`) reads
    `inst/extdata/references.csv`: one row per reference the package has
    met (`xenpanc_geosketch`, `flex`, `wu`, `wu_minor`), with its
    citation, UBERON tissue, label column, type count, anchor table and
    getter. Add a row whenever a reference is added. A class to manage
    references was raised on 2026-12-25 and is not settled. The proposal
    under the zero-S4 rule: the data stays a plain SummarizedExperiment,
    the catalogue a data.frame, and anchors that must travel with a
    reference go in `metadata(ref)`.
  - `R/ontology.R` (exported): `referenceCellTypes(ref)` lists a
    reference's labels with their anchors (shipped: `"wu_minor"`, in
    `inst/extdata/anchors/`); `cellTypeContext(ref, label, panel, tissue)`
    returns tables of markers, ancestors, descendants, GO and UBERON
    relations, built on `clMarkers()`, `clAncestors()` and
    `clDescendants()`. Hierarchy queries go to `cl.db` (ontoProc2, in
    Suggests); markers come from `inst/extdata/ontology/cl_markers.rds`,
    built by `inst/scripts/ontology/build_cl_markers.R` from CL, PR,
    ComplexPortal and GO. The table stores entailed relations once, on the
    CL term where they originate: asserted-only edges miss CD8A/CD8B,
    which CL reaches only through the CD8 co-receptor complex.
    Inheritance and the most-specific-complex rule apply at query time.
    The HER2+ panel is `inst/extdata/panels/her2_xenium_breast.txt`.
  - **No 550 MB download in tests, examples or CI.** `clFixture()` returns
    `inst/extdata/ontology/cl_fixture.db` (0.6 MB), a `cl.db` subset built by
    `inst/scripts/ontology/build_cl_fixture.R ... seeds`: the Wu minor
    anchors and the CL terms the tests, examples and vignette use, with all
    their ancestors and their descendants to distance 2, under cl.db's own
    table names. On those terms every function answered identically to the
    full CL 2026-06-08 (checked 2026-12-25). For other terms its results are
    incomplete, so it carries an `sdj:fixture` row and the package says so
    once per session. Rebuild it whenever the marker table moves to a new CL
    release, or when the tests, examples or vignette use a new term. `pr.db`
    needs no subset: only `build_cl_markers.R` reads it. Not yet done:
    examples and the vignette still use the full `cl.db`, and there is no
    CI workflow.

- **Throughput: `rctdTiming()` (`R/timing.R`, added 2026-12-28).** One
  tile per worker count, each in a new R process (callr), memory of the
  process tree sampled from outside with ps, so forked workers count; both
  CRAN, portable to Windows. It returns a data.frame; it changes no object,
  so it records no `.step()`. Children use the INSTALLED package. Every
  child starts from the caller's `.Random.seed` (copied, never seeded), so
  `calls_agree` is meaningful. `inst/scripts/timing/time-tile.R` drives it
  from a store; results on XZBREAST5K are in the README there. On Windows
  spacexr's `MulticoreParam` gives 1 worker; a `BPPARAM` argument in
  spacexr would fix it, and Vince is raising that with its authors.

- **Warnings in a fit (0.0.21).** `rctdSplitTiled()` records warnings
  from `createRctd`, `runRctd` and SPLIT where they arise
  (`.withWarnings()`), keeps them in the tile cache, returns them in
  `metadata(x)$warnings` (stage, tile, message), counts them per tile in
  `metadata(x)$tiles$warnings`, and re-signals each distinct one once at
  the end. This was prompted by the 5K fit's unprinted "There were 33
  warnings": 24 are the per-tile reference downsampling. The other 9 are
  Matrix's "sparse->dense coercion: allocating vector of size 1.9 GiB",
  once per SPLIT block (~49,900 cells x 5,021 genes, dense). Both are
  benign; traced on 2026-12-29 by `warnsrc.R`, run on largerctd.

- **HER2+ references and Rep2 fits (0.0.29, 0.0.30).**
  `inst/scripts/references/build_breast_refs.R` (moved from
  `~/PUNKST/rctd/build_refs.R` and `build_wu_minor.R`) builds
  `ref_her2pos_flex.rds` and `ref_wu_major_minor.rds` from GEO: one Wu
  object with both `celltype_major` (the `labelCol`) and `celltype_minor`
  in `colData`; set `metadata(ref)$labelCol` to switch level. Counts and
  labels are identical to the old `ref_flex` / `ref_wu` / `ref_wu_minor`,
  so RCTD cache keys match and old caches resume (checked 2026-12-30).
  On OSN since 2026-12-30, with getters `her2posFlexReference()` and
  `wuReference()` (0.0.30), which return paths like the other getters.
  `inst/scripts/fits/her2pos-rctd.R` (until 2027-01-01
  `her2pos-rep2-rctd.R`) fits Rep1 or Rep2 (`SDJ_SECTION` = `her2pos` or
  `her2posRep2`) with all three at Rep1's settings (`SDJ_CORES`; `SDJ_REF_DIR` for local copies instead of
  the getters; `SDJ_SUBSET` for a smoke test), for the Linux machine.
  Run there on 2027-01-01 with 0.0.34 (figures and the Rep1 comparison in
  `inst/scripts/fits/README.md`); the three results are on OSN, returned
  by `fitResult("her2posRep2", "<reference>")` (0.0.35). Rep1's fits
  (2026-12-18, a script outside the repo) are unpublished; a refit with
  `her2pos-rctd.R` is pending (smoke-tested on 1,500 cells, 2027-01-01).

- **Fitted results: `listResults()` / `fitResult()` (`R/catalog.R`,
  0.0.35).** `inst/extdata/results.csv` has one row per published fit:
  `id`, `section` (the store getter's prefix), `method` (the function
  that made it, so far only `rctdSplitTiled`), `reference` (a
  `listReferences()` name) and provenance (version, seed, date, recipe).
  `fitResult(section, reference, method)` returns the path; `reference`
  and `method` may be omitted when only one fit matches. Download details
  stay in `.osnResources`, keyed by the result's `id`, which
  `resourceCached()` also accepts. Decided by Vince on 2027-01-01, so that
  a new fit is a row, not an exported function: `*Result` names did not say
  which method made the fit, and there was one function per section ×
  method × reference. `xenpancResult()` and `xzbreast5kResult()` remain, as
  aliases (`alias` column); add no more `*Result` getters. Publishing a
  result: upload it, add a `results.csv` row and an `.osnResources` row
  with its MD5 and size; `test-store.R` checks the two agree.

- **5K result: `inst/scripts/make-xzbreast5k-result.md`.** This is the
  whole XZBREAST5K section fitted against `ref_wu_5k.rds` (built by
  `inst/scripts/references/build_wu_5k.R`): 539,851 of 699,110 cells
  fitted. Both are on OSN, with getters `xzbreast5kResult()` and
  `xzbreast5kReference()` (added 2026-12-29). Linux timings are in
  `inst/scripts/timing/README.md`.

- **punkst: `inst/ADRs/punkst-thin-layer.md` (accepted in outline
  2026-12-29).** Reference-free factor analysis (punkst, the FICTURE
  successor) from the stores, as a thin layer in this package: no
  reticulate, no Python, no dependency on punkstR (Vince's
  `vjcitn/punkstR`, S7 classes, Python export; its logic is borrowed).
  Binary through env var `PUNKST` (else `PATH`). Transcripts exported
  with arrow from `points/transcripts/points.parquet`, with `cell_id`
  mapped to the section's column index. Hexagon model first, then
  `tile-op --annotate-cell` gives per-cell mixtures as `punkst_*`
  colData columns plus one `.step()`. Implemented 2026-12-29 as
  `punkstParams()` / `punkstFit()` (`R/punkst.R`):
  - decode `--single-molecule` only, and unassigned transcripts kept in
    the model and the decode (open questions 1 and 3, settled by Vince);
    questions 2, 4 and 5 remain open;
  - **no seed argument** (0.0.28): punkst's `--seed` is drawn inside
    `punkstFit()` by `sample.int(1e9, 1L)` from the caller's stream.
    Keep it in 1..1e9: punkst turns seeds <= 0 into an unrecorded
    `random_device` draw, and `topic-model` computes `seed + epoch` in
    int32. `topic-model` gets `--reproducible-init`, without which it is
    reproducible only on one thread (and `--transform` is unseeded); with
    it, every stage but the decode is byte-identical at any `threads`,
    and the decode is within 1e-6 (checked per stage on the Rep1 crop and
    whole section). `model_threads` was removed with it;
  - toy: `inst/extdata/toy/punkst_toy/`, a simulated store (rebuild with
    `Rscript inst/scripts/make-punkst-toy.R inst/extdata/toy/punkst_toy`);
    with `set.seed(1)` 896 of 900 cells' top factor is their simulated
    type, in 1 s, but 3 of 20 seeds give a model merging two types (with
    or without `--reproducible-init`; open question 2 of the ADR);
  - tests and the example skip when the binary is absent. To run them,
    set `PUNKST` to the binary built in the punkst checkout's `build/`
    (`bin/punkst`; build recipe in the ADR).

- **Remote image stores: `inst/ADRs/remote-image-stores.md` (Proposed,
  2026-12-28).** Images in their own SpatialData store on S3 (OSN or R2),
  joined at read time to a local core store through a manifest, since the
  format has no store-to-store reference. Remote reads tested on
  2026-12-28 with `BiocXenZarr/test/rep1_focus_l2.zarr`. Rarr and
  `ZarrArray()` read HTTPS URLs. Devel spatialdataR (after #296, Rarr
  >= 2.3.11) reads the store over HTTPS as is, `readSpatialData()` and
  `readImage()` alike, and joins the image with `image<-`; no upstream
  change is needed. 1.0.0 / 0.99.36 cannot (`list.files()` in
  `.validate_multiscales_paths()`). Python spatialdata 0.9.0's
  `read_zarr()` refuses remote stores, but its private
  `_read_multiscale()` reads the element. 7 open questions; write no
  code from it until they are settled.

- **Saving results: `inst/ADRs/result-serialization.md` (Proposed,
  2026-12-30).** Prompted by the Rep2 `saveRDS()` failure (devel
  spatialdataR `5d68fd0` reads `"X"` out of memory). Options: results hold
  their data (`.inMemory()`, done for `rctdSplitTiled()` in 0.0.33);
  delayed assays saved with alabaster (round-trips a whole result; nested
  `data.frame`s become `DFrame`s) or HDF5SE (sparse stored dense by
  default); results written into a store copy with `writeTable()`; or
  upstream (no Zarr counterpart of `saveHDF5SummarizedExperiment()`
  exists; alabaster has no Zarr backend). `punkstFit()` realises too
  (0.0.34, decided by Vince). Devel `"X"` is a `DelayedMatrix` over a
  `CSC_ZarrSparseMatrixSeed` (checked 2027-01-01). 5 open questions.

- **Stores on OSN** (`BiocXenZarr/` in `bir190004-bucket01`), each with a
  getter built on `cachedZarrStore()`: download once into BiocFileCache,
  MD5 checked before caching, unzipped beside the zip. `xenpancStore()`
  (`xen2panc.zarr.zip`); `her2posStore()` (`her2posbrcaXZarr.zip`, 3.7 GB,
  with images; added 2026-12-28, provenance partly inferred, see
  `inst/scripts/make-her2pos-store.md`); `xzbreast5kStore()`
  (`xzbr5k.zip`, 2.2 GB, no images; added 2026-12-28, see
  `inst/scripts/make-XZBREAST5K.md`); `her2posRep2Store()`
  (`her2posRep2.zarr.zip`, 3.3 GB, with images, HER2+ Replicate 2 from
  GEO GSM7780154; added 2026-12-28, provenance fully recorded, see
  `inst/scripts/make-her2pos-rep2-store.md`). Write a getter only once its file is
  on OSN, so no getter points at a 404.
  - New stores from a Xenium outs zip: `inst/scripts/stores/xenium-to-store.R`
    (env var `SDJ_SDIO_PY`, a Python with spatialdata-io). It checks the
    store against the bundle, zips it and writes `provenance.json` / `.md`
    for the recipe. Rebuilding Rep1 with it on 2026-12-28 reproduced
    `her2posStore()`'s table exactly. It built `her2posRep2Store()`'s store.
  - Xenium 1.0.1's `transcripts.parquet` (fastparquet 1.0.0) has a footer
    row total of 1,000,000; its row groups hold 42,638,083. R arrow's
    `nrow()` trusts the footer; sum the row groups instead.
  - The user's R profile sets `options(error = recover)`, under which
    Rscript continues past `stop()`. Scripts set `options(error = ...)`
    to quit.

See `NOTES-pdac-section.md` for the sample-specific findings that motivated
the QC functions, including the CEACAM8 cross-reactivity characterization.
