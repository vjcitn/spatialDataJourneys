# ADR: punkst factor analysis from the package's stores, as a thin layer

- **Status:** Accepted in outline by Vince on 2026-12-29: a thin layer
  inside spatialDataJourneys, no reticulate, starting with the hexagon
  model. On the same day Vince settled open questions 1 (decode mode:
  `single_molecule`) and 3 (unassigned transcripts stay in the model
  and the decode). Questions 2, 4 and 5 are open. Implemented as
  `punkstParams()` / `punkstFit()` in `R/punkst.R`, step 1 of the test
  sequence done.
- **Date:** 2026-12-29
- **Related:** punkst (upstream `github.com/Yichen-Si/punkst`; the local checkout, at
  commit `df49d8b` of 2026-12-23, is Vince's fork `vjcitn/punkst`), punkstR (Vince's exploratory R
  interface, version 0.0.0.9000), `panelQC()` and
  `inst/scripts/viz/section_tx.R` (transcripts read with arrow),
  `rctdParams()` / `rctdSplitTiled()` (the pattern followed here),
  `tileCache()`, and the design constraints in `CLAUDE.md`.

## Terms and symbols

| Term | Meaning |
|---|---|
| punkst | A C++ command-line toolkit for segmentation-free factor analysis of high-resolution spatial transcriptomics. It is the successor of FICTURE. One binary, `punkst`, with subcommands. |
| section | `table(sd)` of a store: a `SingleCellExperiment` with cells in columns (see `CLAUDE.md`). |
| transcript | One row of the store's `points/transcripts/points.parquet`: `x`, `y`, `z` (microns, intrinsic coordinates), `feature_name`, `cell_id`, `overlaps_nucleus`, `qv`, and others. |
| hexagon | A unit of a hexagonal grid laid over the section. Every transcript falls in exactly one hexagon. |
| `h` | Centre-to-centre distance of the hexagon grid, in µm (`--hex-grid-dist`). punkst's examples use 12–18. |
| factor, `K` | A topic of the LDA model, and the number of them (`--n-topics`). |
| model | A gene × `K` matrix of pseudo-counts, written by `topic-model` as `<prefix>.model.tsv`. |
| decode | `pixel-decode`: the factor probabilities of each pixel (`--pixel-res`, µm) or each molecule (`--single-molecule`), computed from the model and the neighbouring anchors. |
| anchor | A point of a finer grid, of spacing `h / n_moves`, used by the decode. |
| per-cell mixture | The decoded probabilities summed over a cell's transcripts by `tile-op --annotate-cell`, then normalised. |
| `N` | A number of transcripts, given as log10(N) when N ≥ 10^6. |

## Context

The package types cells against a reference (RCTD, then SPLIT). punkst
asks a different question: it uses no reference and no segmentation,
learns `K` expression programmes from hexagons of transcripts, and
assigns each transcript a probability over them. Placing the two side by
side shows:
- where the reference is missing a programme the tissue has (xenpanc's
  geosketch reference has no DC, NK or granulocyte classes);
- where a cell's RCTD call rests on transcripts that the spatial
  neighbourhood attributes to something else.

Vince's punkstR already wraps the binary. What it does:
- runs `punkst` and its Python helpers with `system2()`;
- exports transcripts through a Python `spatialdata` reader;
- keeps a stage manifest so unchanged stages are skipped;
- writes hexagon results back into a sidecar SpatialData store, through
  Python;
- represents configuration, stages and runs as S7 classes.

Four things make it a poor fit here as it stands:
- **The S7 classes.** S7 is not S4, but the package's rule is zero new
  classes. Parameters are S3 lists, results are the input section with
  columns added, and provenance is the journey.
- **The Python export.** It needs `spatialdata` with zarr ≥ 3, a separate
  venv, since the system Python stays at zarr < 3. The parquet the stores
  already hold is readable with arrow, which needs no Python. Reading the
  directory with arrow also avoids spatialdataR 1.0.0's
  `readPoint()`, which reads only `part.0.parquet`: 6.8 M of the 5K
  store's 109.4 M transcripts, log10 N = 6.83 of 8.04.
- **Results stop at hexagons.** punkst returns a factor mixture per cell
  when the tiled transcripts carry `cell_id`, through
  `tile-op --annotate-cell`. That is what makes it comparable with RCTD,
  and punkstR does not use it.
- **A second cache and a second provenance record.** The manifest and
  `uns["punkst"]` duplicate `tileCache()` and `metadata(x)$journey`.

punkstR's logic is sound and will be borrowed:
- the stage-skip idea;
- the readers for the model, hexagons and features;
- `match_xy()` (punkst's hexagon keys are random and not unique, so
  hexagons are matched by centre);
- the greedy factor pairing by cosine in `punkst_compare_runs()`.

## Decision

1. **A thin layer in spatialDataJourneys.** It adds no dependency on
   punkstR, no reticulate and no Python. Everything runs through
   `system2()` on the `punkst` binary, plus R arrow.
2. **The hexagon model first:**
   - `pts2tiles` → `tiles2hex` → `topic-model` → `pixel-decode` →
     `tile-op --annotate-cell`;
   - the cell-count baseline (LDA on the `"X"` assay) is deferred.
3. **Locating the binary:**
   - the env var `PUNKST` names it, with the executable on `PATH` as the
     only fallback;
   - otherwise an error says how to set it.
   - No path is ever written into package code.
   - `punkst` is a system requirement, checked by a `.needPunkst()` like
     `.needPkg()`. Tests and examples that need it are skipped when it is
     absent.
4. **Zero new classes.**
   - Parameters come from `punkstParams()`, an S3 list printed like
     `rctdParams()`.
   - The result is the input section with columns added, in its own
     class.
   - One `.step()` records the run.

## Design

### Export (`.punkstExport()`, internal)

- Open `<store>/points/transcripts/points.parquet` with
  `arrow::open_dataset()`.
- Keep `x`, `y` (intrinsic: already microns; never transform), `feature_name`,
  `cell_id`, `overlaps_nucleus`.
- Filter `qv >= min_qv` (default 20).
- Restrict to the section's genes (`rownames(x)`), so the model and the
  RCTD fit see the same panel. This also drops the controls, since a
  store's table holds none, so neither `is_gene` (Xenium 3.x) nor the
  control-probe regex (Xenium 1.x, which lacks `is_gene`) is needed.
  The counts read, dropped as off-panel, written, and written within a
  cell of `x` are kept in `metadata(x)$punkst$export`.
- Restrict to the bounding box of `x`'s cells, widened by
  `max_cell_diameter`, so a section cropped in R is fitted on its own
  region without a cropped store.
- `cell_id` comes in two conventions:
  - Xenium 1.x: `int32`, with `-1` for unassigned;
  - 3.x: string, with `"UNASSIGNED"`.
- In both, map the ID to the section's column index, with `0` for
  unassigned or not in the section. punkst then sees one integer
  column, and joining back to `colnames(x)` is exact.
- Write a tab-separated file with a header line starting `#`, which
  punkst skips as a comment (no `--skip`), batch by batch
  through `arrow::Scanner` rather than collecting it. The 5K store has
  log10 N = 8.04. The file goes in the cache entry, not `tempdir()`.
- The parquet footer row total may be wrong (Xenium 1.0.1,
  fastparquet). Count rows as they are written, never with `nrow()`.

### Stages (`.punkstStage()`, internal)

Each stage is one `system2()` call, logged to a file in the cache entry.
When a stage fails, the error shows the end of its log.

| stage | command | key parameters (`punkstParams()`) |
|---|---|---|
| tiles | `pts2tiles` | `tile_size` (500 µm) |
| hexagons | `tiles2hex --randomize` | `hex_grid_dist` `h` (12) |
| model | `topic-model --sort-topics --transform --reproducible-init` | `n_topics` `K` (12), `n_epochs` (2), `min_count_per_feature` (20), `min_count_train` (20) |
| decode | `pixel-decode --single-molecule --output-binary` | `n_moves` (2), `min_init_count` (20), `top_k` (3) |
| cells | `tile-op --annotate-cell --binary` | `max_cell_diameter` (50); `--k-out` is `K` |

Every stage takes `threads`, and those that draw random numbers take
the seed (see Randomness). The pixel decode (`pixel_res`) is not offered, by decision
(open question 1); `exclude_feature_regex` was dropped, since the export
already restricts to the section's genes.

- **Caching.**
  - Each stage's output directory is keyed on a digest of its parameters
    and the key of the stage before it, under `tileCache()`, in the
    style of `rctd_<digest>`.
  - The export is keyed on the store's transcript files (names, sizes)
    and the filters.
  - A stage whose key matches is not rerun. Changing `K` reruns the
    model, decode and cells, but not the export, tiles or hexagons.
- **Randomness.**
  - punkst is seeded only by `--seed`, an `int32`. There is no seed
    argument in R (decided 2026-12-29): under the package's rule (no
    `set.seed()` in functions) `punkstFit()` draws one integer with
    `sample.int(1e9, 1)` from the caller's stream, so a user who seeds
    before the call gets a reproducible run.
  - Why that range: punkst replaces a seed of 0 or less with an
    unrecorded `std::random_device` draw (`tiles2hex`, `topic-model`,
    `pixel-decode`), and `topic-model` reseeds each epoch with
    `seed + epoch` and `seed + n_epochs + epoch` in signed 32-bit
    arithmetic (`fit_lda.cpp`), which a seed near 2^31 − 1 would
    overflow. Up to 0.0.27 the draw was `sample.int(.Machine$integer.max,
    1)`, which gives the same integer for one R seed whenever it is below
    10^9 (R masks the same random bits), as the Rep1 seed was.
  - The seed is recorded in the journey and in the cache keys, so a
    resumed run needs the same R seed.
  - The model is trained with `--reproducible-init`, which seeds each
    hexagon's initialisation separately and passes the seed to
    `--transform`. Without it (up to 0.0.27, `model_threads = 1` then
    being the remedy) training was reproducible only on one thread: two
    4-thread runs with one seed gave different models, and the
    per-hexagon mixtures of `--transform` (`m.results.tsv`) were unseeded
    (internal `--seed -1`) and differed between identical runs.
  - Checked 2026-12-29 on the Rep1 crop (10,000 cells, 2.26 M
    transcripts), each stage's files hashed, and on the whole section:
    - export, `pts2tiles`, `tiles2hex`: byte-identical at 1, 2, 4
      threads;
    - `topic-model --reproducible-init`: `m.model.tsv` and
      `m.results.tsv` byte-identical at 1 and 4 threads and on rerun,
      on the crop and on the whole section (34.4 M transcripts);
    - decode and aggregation of one model: byte-identical on rerun at a
      given thread count; across 1, 2 and 4 threads, per-cell
      probabilities within 1e-6 (summation order), no top factor
      changed. So a run reproduces exactly at the same `threads`, and to
      within 1e-6 at another.
    - The toy (one 500 µm tile) cannot show effects across tiles; on it
      `tests/testthat/test-punkst.R` checks that fresh 1- and 4-thread
      runs give an identical model and the same calls.

### Results (`punkstFit()`, exported)

The function returns the section restricted to cells with at least one
transcript kept, with these `colData` columns:

| column | content |
|---|---|
| `punkst_prob` | matrix column, cells × `K`, the per-cell mixture (rows sum to 1), like the deconvolution weights |
| `punkst_top` | factor with the largest probability, a factor of `K` levels |
| `punkst_top_prob` | that probability |
| `punkst_n_tx` | transcripts of the cell that entered the decode |

- `metadata(x)$punkst` holds the model (gene × `K`), `h`, `K`, the seed,
  the punkst version, and the cache key. The binary has no `--version`
  (checked 2026-12-29), so the version is the commit it was built from,
  supplied through an optional env var `PUNKST_COMMIT` or recorded as
  unknown.
- The hexagon and pixel outputs stay in the cache entry for viewing.
  Their layout is internal, as with the RCTD cache.
- The prefix (`prefix =`, default `"punkst"`) keeps several runs apart:
  a second run with another `K` uses `prefix = "punkst_k20"` and so on;
  reusing a prefix already in `colData(x)` is an error. This follows the multi-reference ADR's
  convention, without settling its open questions.

### Comparison with RCTD (exported, later)

- Factor-to-type cosine between the model and `referenceMeans()` over the
  shared genes.
- punkst's own `reference-screen` (`docs/modules/screen-ref.md`)
  screens reference profiles against the fitted factors: `--model`,
  `--results` and `--references` (feature × profile TSV). Feeding it
  `referenceMeans(orientation = "genes_x_types")` may make the cosine
  comparison redundant. Try it before writing one.
- A crosstab of `punkst_top` against RCTD's `first_type`.
- Per RCTD type: the entropy of the per-cell mixture.

These read existing columns, record no `.step()` and change no object.

## Test sequence

1. Toy, done 2026-12-29:
   - `inst/extdata/toy/punkst_toy/` (0.4 MB), a simulated store built by
     `inst/scripts/make-punkst-toy.R` (seeded): 900 cells in three
     vertical bands of types A, B, C over 300 × 300 µm, 15% of cells
     (95) of a type other than their band's, 60 genes in three marker
     blocks, Poisson(60) transcripts per cell scattered N(0, 3 µm), and
     10% unassigned background, 59,383 transcripts in all;
   - `punkstFit(x, toy, punkstParams(n_topics = 3L))` runs in 1 s. When
     each factor is one simulated type, the top factor is the cell's type
     for nearly every cell, off-band ones included, so the calls are per
     cell, not per domain. With 0.0.28, `set.seed(1)` gives 896 of 900
     (805 of 805 in their band's type, 91 of 95 off it); 0.0.27 drew
     another punkst seed from `set.seed(1)` and gave 899 (94 of 95);
   - the model itself depends on the seed. Over R seeds 1 to 6, 601,
     878, 893, 896, 896 and 899 of 900 cells were called correctly: with
     seed 4 two types shared a factor. Trained directly with 20 punkst
     seeds, 3 of 20 models put two factors on one marker block, with and
     without `--reproducible-init` alike (identical scores seed for seed),
     so this is punkst's training at `K` = 3, not the flag. See open
     question 2;
   - `tests/testthat/test-punkst.R` (51 expectations) checks this, the
     export and resuming, and is skipped without the binary.
2. A crop of HER2+ Rep1 (`her2posStore()`): Xenium 1.x conventions,
   integer `cell_id`. Done 2026-12-29:
   - the 10,000 cells nearest the section's median (`.centralCells()`),
     a 1.5 × 1.5 mm window, at the defaults (`h` 12, `K` 12, 4 threads);
   - 2.26 M transcripts exported in 2 s (3,359 off-panel; 82% in a cell
     of the crop), 11 s in all, the decode taking 4 s;
   - every cell decoded, and `punkst_n_tx` equals Xenium's
     `transcript_counts` in 9,901 of the 10,000 cells; the other 99 have
     1 to 30 fewer (median 2), never more (checked 2026-12-30), so the
     `int32` `cell_id` and `-1` unassigned map correctly;
   - median top-factor probability 0.76 (toy: 1.0).

   The figures here are from the rerun with `--reproducible-init`
   (0.0.28). The first runs, without it, gave the same picture with two
   ERBB2 mixtures in the crop instead of one; their factor numbers do not
   carry over.

   Against the Rep1 RCTD fits with the Flex and Wu minor references
   (`first_type`, rejects apart), most factors are one type:
   - F0 invasive tumour (FASN, ABCC11; all 959 Flex invasive and
     proliferating tumour cells);
   - F1 stroma; F4 GJB2/MMP1/ACTA2 CAFs (Wu myCAF-like);
   - F2 DCIS, luminal and myoepithelium (Flex Myoepi ACTA2+ 433, KRT15+
     211, DCIS 2 207); F6 monocytes and DCs (Flex Macrophages 1);
     F7 macrophages (Flex Macrophages 2); F8 endothelium; F9 B and
     plasma cells; F10 perivascular and smooth muscle (MYH11; Flex
     perivascular-like 193).

   Where the factors cut across the reference:
   - F3 is T/NK but also takes 131 Flex B cells and the LAMP3+ DCs:
     dense mixed infiltrates;
   - F5 (ERBB2 17% of the factor, 21% of the crop's ERBB2, with stromal
     genes) is the top factor of 336 cells, 260 of which Flex calls
     "Stromal": a tumour–stroma mixture;
   - F11 is the top factor of only 12 cells, with a mixed gene list
     (CSF3, OPRPN, TAC1, IL2RA; ERBB2 13%);
   - 444 of the 773 cells Flex rejects have F0 (tumour) on top.

   So one of 12 factors goes to a tumour–stroma mixture and one to
   almost no cells: a larger `K` need not give more types (open
   question 2).

   The whole of Rep1, same settings (seed 844826456, drawn after
   `set.seed(20261229)`):
   - 34.4 M transcripts (log10 N = 7.54) exported in 24 s; 3.2 min in all
     (`pts2tiles` 44 s, `tiles2hex` 6 s, model 8 s on 4 threads, decode
     78 s, aggregation and reading the result about 30 s), 2.5 GB peak
     resident. The first run, with the model on one thread, took 2.7 min
     (model 13 s); the other differences are run-to-run variation;
   - 164,734 of 167,780 cells decoded, median top probability 0.77.
     The decode leaves out molecules that no anchor reaches: 19,384 of
     the 32.1 M transcripts in cells (0.06%), all from cells in sparse
     tissue (median transcripts within 12 µm: 160, against 479 for cells
     that keep all theirs). The 3,046 undecoded cells are nearly empty
     (median 1 transcript; 38 have 20 or more). These depend on the
     anchors, not the model, and were the same in the first run. They
     are stated in `punkstFit()`'s `@return`.

   Factors, set against the crop's by cosine of their gene profiles
   (≥ 0.93 for eight of 12) and against the Flex and Wu (minor mapped to
   major) fits:
   - kept from the crop: invasive tumour F0 (ERBB2 47% of the factor),
     fibroblasts F2 (MEDAG, PDGFRA, DPT), T and B lymphocytes F3, CAFs F4
     (GJB2, LRRC15), monocytes and DCs F8 (ITGAX, CD1C), endothelium F9,
     macrophages F10 (CD163, MRC1, CD14, with the mast cell genes CTSG,
     CPA3), plasma cells F11;
   - new on the whole section: DCIS/luminal F1 (ESR1, SCGB2A1, CEACAM6;
     Flex DCIS 1 and 2), basal myoepithelium F7 (KRT5, KRT14, KRT6B; Wu
     "Normal Epithelial"), and adipose stroma F5 (ADH1B, ADIPOQ, LEP,
     SFRP4);
   - the crop's ERBB2–stroma mixture recurs as F6 (cosine 0.92; ERBB2
     23%), top for 2,747 cells, 1,936 of them Flex "Stromal".
   - B cells (5,458 in Flex) split between F3 (2,646) and F11 (2,464).
   - Against the first whole-section run (cosines of the gene
     profiles): tumour, DCIS, lymphocytes, the ERBB2–stroma mixture,
     myoepithelium, endothelium and plasma cells match at ≥ 0.99. The
     first run's CAF factor has two counterparts (F4 0.98, F2 0.93), and
     its myeloid factor two (F8 0.93, F10 0.78). Its SFRP4 fibroblast,
     CXCL12/PTGDS fibroblast and adipocyte factors are all best matched
     by the adipose stroma factor F5 (0.86, 0.76, 0.63).

   The border reading of the crop is only partly borne out. Median
   distance to the nearest cell whose top factor is the tumour factor
   is 115 µm for F6 cells, 106 µm for CAF (F4) cells, 102 µm for DCIS
   (F1) cells and 283 µm for the other fibroblasts (F2). So F6 cells lie
   as near tumour as the CAFs do, but are not adjacent to it. ERBB2 in
   stroma between tumour nests fits better than spillover from a
   neighbouring cell.

   Of the cells RCTD rejects, punkst puts most in epithelium: Flex
   13,418 to F0 and 5,550 to F1 of 24,175; Wu 16,156 and 9,581 of
   41,244.
3. Whole xenpanc (`xenpancStore()`), set against the existing RCTD
   result (`xenpancResult()`).
4. XZBREAST5K (`xzbreast5kStore()`) on the Linux machine, under
   `caffeinate -i` or tmux, with timings recorded as in
   `inst/scripts/timing/README.md`.

The binary was rebuilt on 2026-12-29 from commit `df49d8b`, in 1.4 min:
- in the checkout's own `build/`, with the cmake that biocmake installs
  (none is on `PATH`);
- with `-DFETCH_TBB=ON -DENABLE_IMAGE_OUTPUT=OFF -DENABLE_REMOTE_IO=ON`:
  oneTBB built from source, libcurl and zlib from the macOS SDK, no
  libpng, and nothing from Homebrew.

`pts2tiles`, `tiles2hex`, `topic-model` (`K` = 6) and `pixel-decode`
then ran on punkst's bundled example in 3.2 s.

## Consequences

- No Python and no new class. The package's tests skip the punkst tests
  where the binary is absent, so CI stays unaffected.
- punkstR is not superseded. It stays the general wrapper, with hexagon
  writeback for napari users. The two can converge later if the readers
  are shared.
- The comparison with RCTD needs no write path. Writing `punkst_*` columns
  into a store uses `writeTable()` on a clone, with the caveats in
  `CLAUDE.md`.

## Open questions

1. *Settled 2026-12-29:* the decode is `single_molecule`, punkst's
   recommendation for imaging data. The `pixel` decode is not offered.
2. Defaults for `h` and `K` on a 300–500 gene panel versus 5K. Should `K`
   start near the reference's type count? And what of the model's
   dependence on the seed (3 of 20 toy models merge two types): more
   epochs, restarts and keeping the best, or a diagnostic such as two
   seeds compared by factor cosine?
3. *Settled 2026-12-29:* unassigned transcripts (`cell_id` 0), and
   those of cells not in `x`, enter the model and the decode, and are
   dropped only when the per-cell mixtures are read.
4. Should nuclear and cytoplasmic mixtures (`overlaps_nucleus` as
   `--icol-s`) become columns too, or stay in the cache? For now
   `--icol-s` is not passed; the export writes the `nucleus` column, so
   adding it changes only the last stage.
5. Should the punkst binary version be part of the cache key? It is
   needed for correctness across rebuilds, but a rebuild then invalidates
   every cached run.
