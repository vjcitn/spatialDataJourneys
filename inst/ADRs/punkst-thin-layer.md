# ADR: punkst factor analysis from the package's stores, as a thin layer

- **Status:** Accepted in outline by Vince on 2026-12-29: a thin layer
  inside spatialDataJourneys, no reticulate, starting with the hexagon
  model. The open questions at the end are not settled.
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
- Drop controls:
  - by `is_gene == TRUE` where the column exists (Xenium 3.x: the 5K
    store);
  - otherwise by name, with the package's control-probe regex
    (Xenium 1.x: HER2+ Rep1, which has neither `is_gene` nor
    `codeword_category`).
- Restrict to the section's genes (`rownames(x)`), so the model and the
  RCTD fit see the same panel. Report how many transcripts each filter
  removed.
- `cell_id` comes in two conventions:
  - Xenium 1.x: `int32`, with `-1` for unassigned;
  - 3.x: string, with `"UNASSIGNED"`.
- In both, map the ID to the section's column index, with `0` for
  unassigned or not in the section. punkst then sees one integer
  column, and joining back to `colnames(x)` is exact.
- Write a tab-separated file with a header (`--skip 1`), batch by batch
  through `arrow::Scanner` rather than collecting it. The 5K store has
  log10 N = 8.04. The file goes in the cache entry, not `tempdir()`.
- The parquet footer row total may be wrong (Xenium 1.0.1,
  fastparquet). Count rows as they are written, never with `nrow()`.

### Stages (`.punkstRun()`, internal)

Each stage is one `system2()` call, logged to a file in the cache entry.
When a stage fails, the error shows the end of its log.

| stage | command | key parameters (`punkstParams()`) |
|---|---|---|
| tiles | `pts2tiles` | `tile_size` (500 µm) |
| hexagons | `tiles2hex --randomize` | `hex_grid_dist` `h` (12), `min_count` |
| model | `topic-model --sort-topics --transform` | `n_topics` `K` (12), `n_epochs` (2), `min_count_per_feature`, `min_count_train`, `exclude_feature_regex` |
| decode | `pixel-decode --output-binary` | `decode_mode` (`"pixel"` or `"single_molecule"`), `n_moves` (2), `pixel_res` (0.5), `min_init_count` (20) |
| cells | `tile-op --annotate-cell --binary` | `max_cell_diameter` (50), `k_out` |

Every stage also takes `threads` and `seed`.

- **Caching.**
  - Each stage's output directory is keyed on a digest of its parameters
    and the key of the stage before it, under `tileCache()`, in the
    style of `rctd_<digest>`.
  - The export is keyed on the store's transcript files (names, sizes)
    and the filters.
  - A stage whose key matches is not rerun. Changing `K` reruns the
    model, decode and cells, but not the export, tiles or hexagons.
- **Randomness.**
  - punkst is seeded only by `--seed`.
  - Under the package's rule (no `set.seed()` in functions), the default
    `seed = NULL` draws one integer with `sample.int(.Machine$integer.max, 1)`
    from the caller's stream. A user who seeds before the call gets a
    reproducible run.
  - The seed used is recorded in the journey and in the cache key.
  - Whether punkst output is identical across thread counts for one
    seed is to be checked, not assumed.

### Results (`punkstCells()` or similar, exported)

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
- The prefix keeps several runs apart: a second run with another `K` uses
  `punkst_k20_` and so on. This follows the multi-reference ADR's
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

1. Toy:
   - simulated transcripts for the 300 cells of
     `inst/extdata/toy/toy_fit.rds`, with three spatial domains;
   - the recovered factors should match the simulated types;
   - a few seconds.
2. A crop of HER2+ Rep1 (`her2posStore()`): Xenium 1.x conventions,
   integer `cell_id`.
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

1. Decode mode for Xenium: `single_molecule` (recommended by punkst for
   imaging data) or `pixel` at 0.5 µm (recommended by punkst for cell type
   decoding). Run both on the crop?
2. Defaults for `h` and `K` on a 300–500 gene panel versus 5K. Should `K`
   start near the reference's type count?
3. Should unassigned transcripts (`cell_id` 0) enter the model? They
   inform the hexagon factors but belong to no cell. The proposal is to
   keep them in the model and the decode, and drop them only at
   `annotate-cell`.
4. Should nuclear and cytoplasmic mixtures (`overlaps_nucleus` as
   `--icol-s`) become columns too, or stay in the cache?
5. Should the punkst binary version be part of the cache key? It is
   needed for correctness across rebuilds, but a rebuild then invalidates
   every cached run.
