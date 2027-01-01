# ADR: Saving results whose input was read from a Zarr store

- **Status:** Proposed. Raised by Vince on 2026-12-30. Option A is
  applied to both fitting functions (0.0.33, 0.0.34, below); the rest is
  undecided.
- **Date:** 2026-12-30
- **Related:** `.inMemory()` in `R/assert.R` and its test
  `tests/testthat/test-inmemory.R`; `inst/scripts/fits/README.md`;
  `inst/scripts/viz/write_calls.R` (`writeTable()`); `xenpancResult()` and
  `inst/scripts/make-result.md` (how a result is published); the design
  constraints in `CLAUDE.md`.

## Terms and symbols

| Term | Meaning |
|---|---|
| section | `table(sd)` of a SpatialData object `sd`: a `SingleCellExperiment` with counts in assay `"X"` and coordinates in `reducedDim "spatial"`. |
| result | What a fitting function returns: the section, restricted to the cells and genes used, with columns added to `colData` and entries added to `metadata()` (see `CLAUDE.md`, "Zero new S4 classes"). |
| in memory | An assay held whole in RAM: a base `matrix` or a Matrix class such as `dgCMatrix`. |
| out of memory | An assay backed by a file: a `DelayedArray` whose seed is an `OutOfMemoryObject` (`HDF5ArraySeed`, `ZarrArraySeed`, `ZarrSparseMatrixSeed`, ...). `BiocGenerics::containsOutOfMemoryData(x)` is `TRUE` when any part of `x` is. |
| realise | Turn an out-of-memory array into an in-memory one with the same values (`as(m, "dgCMatrix")`, `as.matrix(m)`). |
| `saveRDS()` | BiocGenerics' generic. Its method for `SummarizedExperiment` **stops** when the object contains out-of-memory data; its default method only warns. `base::saveRDS()` bypasses both. |
| HDF5SE | `HDF5Array::saveHDF5SummarizedExperiment()` / `loadHDF5SummarizedExperiment()`: the object as an `.rds` with its assays rewritten into one HDF5 file beside it. |
| alabaster | `alabaster.base::saveObject()` / `readObject()` and the `alabaster.*` family: Bioconductor objects in a language-neutral directory layout (JSON plus HDF5) under the takane specifications. |
| `writeTable()` | Devel spatialdataR's write path: replaces a store's existing table in place (`CLAUDE.md`, "spatialdataR 1.0.0 has no write path"). |
| `B` | A size in bytes, given as log10(B) when B ≥ 10^6. |
| `n_g`, `n_c`, `nnz` | Genes, cells, and non-zero counts of a section's count matrix. |

## Context

On 2026-12-30 the HER2+ Rep2 fit on the Linux machine
(`inst/scripts/fits/her2pos-rep2-rctd.R`, now `her2pos-rctd.R`) ran for 66 min, fitted 116,514
of 118,752 cells, purified them with SPLIT, and then failed at its last
line:

```
Error in saveRDS(res, out) :
  This SingleCellExperiment object contains out-of-memory data so cannot be
  serialized reliably. Please use saveHDF5SummarizedExperiment() ...
```

That machine had spatialdataR from GitHub, `HelenaLC/spatialdataR` branch
`devel`, commit `5d68fd0` (2026-12-09). It reads assay `"X"` as a
Zarr-backed `DelayedArray`: checked on exouser on 2027-01-01 on the Rep2
store, `class(assay(table(sd), "X"))` is `DelayedMatrix` and its seed
`CSC_ZarrSparseMatrixSeed` (ZarrArray's anndata sparse layout), so the
counts stay sparse on disk and `.inMemory()`'s realisation to
`dgCMatrix` is sparse-to-sparse.
spatialdataR 1.0.0 on the Mac reads the same table as a `dgCMatrix`, so
the problem had not been seen.

`rctdSplitTiled()` built its result as `x[g, cells]`. That keeps the
input's assays as they are, so the result kept a pointer into the Zarr
store in BiocFileCache. Saving it with `base::saveRDS()` would have
"worked" and produced a file that opens only on the machine and cache
that wrote it. Results are published as `.rds` files on OSN
(`xenpancResult()`, `xzbreast5kResult()`), so that would have been worse
than the error.

## Done in 0.0.33

`rctdSplitTiled()` now returns `.inMemory(x[g, cells], an, counts)`.
`.inMemory()` puts the in-memory counts the fit already holds into their
assay. It also realises every other assay or `reducedDim` that is out of
memory. Values and dimnames are unchanged. Extra memory is nil for the
counts (RCTD needs them in memory anyway) and small for the coordinates.
`test-inmemory.R` reproduces the refusal with HDF5-backed assays and
checks the repair.

This settles what `rctdSplitTiled()` returns: a result that holds its own
data. It does not settle the general question below.

**0.0.34, decided by Vince on 2026-12-30:** `punkstFit()` does the same,
`.inMemory(x[, keep])`. It never reads the counts itself, so here
realisation is a real cost when the input is out of memory: at most
log10(B) = 8.9 (the 5K section, below), what spatialdataR 1.0.0 loads
anyway. `test-inmemory.R` fits the punkst toy from an HDF5-backed copy of
its section and gets the in-memory fit's probabilities exactly.

## What was established (2026-12-30, on the Mac)

An SCE with a `ZarrSparseMatrix` and a `ZarrMatrix` assay, written with
`ZarrArray::writeZarrSparseMatrix()` / `writeZarrArray()` (ZarrArray
1.2.1, alabaster 1.14.0, HDF5Array 1.42.2):

| Route | Outcome |
|---|---|
| `saveRDS()` | Stops, with the Linux message: the `SummarizedExperiment` method. |
| HDF5SE | Works. The Zarr assays are rewritten as HDF5. By default the sparse assay was stored **dense** (`HDF5Matrix`). |
| alabaster `saveObject()` | Works. The assays are rewritten as HDF5, the sparse one kept sparse (`CSC_H5SparseMatrixSeed`, read back as `ReloadedMatrix`). |
| `base::saveRDS()` | Saves a path, not the data (not tried; this is what the generic guards against). |

alabaster on a whole result, `toy_fit.rds`'s section (300 cells, all
in memory):

- Every value round-trips: the assays, every `colData` column including
  the `weights` matrix column, `journey`, `reference_journey`, `tiles`,
  and each tile's RCTD `config`, `proportions`, gene lists and `log`.
- One class changes: the `data.frame`s nested inside
  `rctd_tiles[[i]]$cell_type_info` come back as `DFrame`s.
- Size: 250,664 bytes as an alabaster directory, against 262,127
  serialised as `.rds`.

Searched on 2026-12-30:

- **No Zarr counterpart of HDF5SE exists.** None was found in ZarrArray
  or elsewhere. ZarrArray's recent additions, in Bioconductor 3.24, are
  `ZarrSparseMatrix` and `writeZarrSparseMatrix()`. Its GitHub
  repository shows work in November 2026, so unreleased devel features
  cannot be ruled out.
- **alabaster has no Zarr backend.** Its takane specifications describe
  JSON and HDF5 only.

Sizes of the counts that would be realised, as `dgCMatrix`:

| Section | `n_g` x `n_c` | `nnz` | log10(B) in memory |
|---|---|---|---|
| HER2+ Rep2 (`her2posRep2Store()`) | 313 x 118,752 | 7,722,046 | 8.0 |
| XZBREAST5K (`xzbreast5kStore()`) | 5,101 x 699,110 | 58,327,284 | 8.9 |

For comparison, the published xenpanc result `.rds` is log10(B) = 7.7.
Even the 5K section's counts fit in memory on the machines in use, and
spatialdataR 1.0.0 already loads them whole.

## The question

Should a result whose input came from a Zarr store:

1. hold all its data in memory, and be saved with `saveRDS()`,
2. keep its out-of-memory assays, and be saved by a route that writes
   them out,
3. be persisted back into the store it came from, or
4. something upstream, not yet available?

The answer may differ by function. `rctdSplitTiled()` restricts to the
reference's genes and needs the counts in memory. `punkstFit()` returns
the whole section (`x[, keep]`) and never reads the counts itself.

## Options

### A. Every result holds its data (the 0.0.33 rule, extended)

Each exported function that returns "the input plus columns" passes its
result through `.inMemory()`. `CLAUDE.md` already asks this of new
functions.

- For: one rule; `saveRDS()` and the OSN `.rds` publishing keep working;
  no new dependency; a result is portable.
- Against: it realises data the function never needed. For `punkstFit()`
  on XZBREAST5K that is log10(B) = 8.9 of counts loaded only so the
  result can be saved. It also discards the link to the store, so a
  result cannot be written back cheaply.

### B. Keep delayed assays; save with alabaster (or HDF5SE)

Results keep whatever the input held. The package documents, or wraps
in a `saveResult()` / `readResult()` pair, alabaster's
`saveObject()` / `readObject()`.

- For: no realisation; alabaster is language-neutral and keeps sparsity;
  it is the current Bioconductor recommendation.
- Against:
  - It writes a full HDF5 copy of the counts, so it is a copy in another
    format, not a saving.
  - Every user must remember the special route, and `saveRDS()` keeps
    failing.
  - The published-result convention (`.rds` on OSN, one file) would
    change to a directory or zip.
  - Nested `data.frame`s come back as `DFrame`s.
  - alabaster joins Suggests.
  - HDF5SE stores the sparse counts dense unless told otherwise.

### C. Write the result into the store

The calls and weights go into the store's table with `writeTable()`, as
`inst/scripts/viz/write_calls.R` does. The store, not an `.rds`, becomes
the thing to share. The counts never move.

- For: the Zarr-native answer; readable from Python spatialdata; no copy
  of the counts; it fits the SpatialData model of one store per section.
- Against:
  - Devel spatialdataR only, with the four problems of HelenaLC/spatialdataR#312.
  - Never write into a cached store, so a store copy per result.
  - It is unclear where `metadata()` (journey, per-tile RCTD state,
    warnings) goes: `uns` in anndata terms, and whether `writeTable()`
    carries nested lists has not been tried.
  - The matrix columns (`weights`, `rctd_weights_full`, `punkst_*`) would
    become `obsm` entries; `write_calls.R` wrote 14 scalar columns only.
- Complement, not substitute: an `.rds` (A) or alabaster copy (B) for R
  users, the store for interchange.

### D. Upstream

- **In ZarrArray,** a `saveZarrSummarizedExperiment()`: the counterpart of
  HDF5SE. Better, it could re-reference the existing Zarr arrays rather
  than copy them when the result is a subset of a store.
- **In alabaster/takane,** a Zarr layout for arrays.
- **In spatialdataR,** a documented way to read the table in memory (a
  flag on `readSpatialData()` / `readTable()`), so the choice is the
  caller's.

Each is a request to other authors; none helps this package now. Vince is
a co-author of spatialdataR; ZarrArray is by Hervé Pagès and others.

### Not an option under the current constraints

A result made only of the new columns (a `DataFrame` keyed by cell id),
without the counts, would avoid the question. It contradicts "a result is
the input section with columns added" in `CLAUDE.md`, so it is listed
only to be ruled out.

## Recommendation (for discussion)

1. **Keep A for `rctdSplitTiled()`.** The data are in memory anyway.
2. **`punkstFit()` realises too** (decided; done in 0.0.34).
3. **Treat C as the interchange path.** Settle what of `metadata()`
   travels, then turn `write_calls.R` into an exported function only
   once #312 is fixed upstream.
4. **Raise D with spatialdataR and ZarrArray.** Ask about an in-memory
   read option, and about a Zarr counterpart to HDF5SE that references
   rather than copies. Ask Vince before posting.

## Open questions

1. Is A the rule for every function returning the input plus columns, or
   only for those that already hold the counts?
2. Should spatialdataR devel's out-of-memory read be treated as the
   future default? If so, which functions must stop assuming in-memory
   input (`.asDgC()` realises silently today)?
3. Is the published-result convention (one `.rds` on OSN) to stay, or
   should alabaster directories (zipped) be accepted alongside?
4. For C, what of `metadata()` must travel with a result written into a
   store, and in what anndata slot?
5. ~~Which Zarr class did devel `5d68fd0` actually return for `"X"`?~~
   Answered 2027-01-01 on exouser: a `DelayedMatrix` over a
   `CSC_ZarrSparseMatrixSeed`, so realisation is sparse-to-sparse (see
   Context).
6. Should anything be raised upstream (D), and with whom first?
