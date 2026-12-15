# spatialDataJourneys 0.0.6

* The `xenpanc` vignette has a subsection "Against the H&E". It draws the
  calls over two 250 µm windows of the 10x H&E image: carcinoma with
  desmoplastic stroma, and a lymphoid B/T junction. Each window shows what
  the calls can and cannot say. The windows are 1000-pixel JPEG tiles in
  `inst/extdata` (610 kB together); the 2 GB image is not distributed.
  `inst/scripts/he_patch.py` makes the tiles. It takes the image and its
  alignment from the environment variables `XENPANC_HE` and
  `XENPANC_HE_ALIGNMENT` and stops if either is unset.
  `inst/scripts/make-he-tiles.md` records the sources, MD5s, the alignment
  and the commands. jpeg is in Suggests.

# spatialDataJourneys 0.0.5

* The `xenpanc` vignette has a section "Looking at the calls": a 10,000-pixel
  square of the section, cropped from `shapes/cell_boundaries` with
  spatialdataR's `crop()`, shown as an interactive overview of cell
  centroids and a 250 µm zoom of cell outlines (ggplotly), coloured by
  confident type, uncertain, rejected or not fitted, with nucleus outlines
  from `shapes/nucleus_boundaries` drawn over the zoom. The hover gives each
  cell's best two-type split from `rctd_weights_unconfident`; doublet-mode
  `weights` are 1 for every singlet by construction. plotly and sf are in
  Suggests.
* The vignette notes that the cell outlines are nuclei expanded by about
  5 µm (no segmentation stain was used), so neighbouring cells meet in
  straight lines and are not membrane-bounded, citing the Segmentation
  chapter of *Orchestrating Spatial Transcriptomics Analysis with
  Bioconductor* (OSTA) for Xenium's segmentation modes. Its title gives the
  analysis version as XOA 2.0 (`xenium-2.0.0.10`), not 3.0.
* `inst/scripts/make-XZARR.md` records the 10x bundle: URL, retrieval
  script, date, size and MD5, its contents, and the run's
  `experiment.xenium` fields, including `segmentation_stain` (empty) and
  the software versions.

# spatialDataJourneys 0.0.4

* The RCTD cache is keyed by its inputs. `rctdSplitTiled()` keeps the tile
  grid, per-tile fits and pooled fit in `<cache dir>/rctd_<digest>`, the
  digest covering the section's counts and coordinates, the reference's
  counts and labels, the tiling and `rctdParams()`. Changing any of them
  starts a new fit; before, a changed reference or parameter resumed the
  old fit silently. The entry name is in the journey. A cache written by
  an earlier version is not used; a warning names the subdirectory to move
  it into if it came from the same inputs.
* `xenpancResult()`: the vignette's fitted result (54 MB), published on the
  Open Storage Network, cached and MD5-checked, so the auditing steps run
  without a fit of one to three hours. Its provenance is in
  `inst/scripts/make-result.md`.
* `cachedZarrStore()`, `xenpancStore()` and `xenpancReference()` register
  a download only after it is complete and its MD5 matches, so an
  interrupted download is never returned from the cache. Entries are
  found by URL as `rname` or `fpath`, and an entry whose file has vanished
  is downloaded again.
* The `xenpanc` vignette calls `S4Vectors::metadata()` throughout, so a
  script extracted from it runs with only `spatialDataJourneys` attached,
  and its ambient-enrichment chunk defines the CEACAM8+/CEACAM6- subset it
  tests.

# spatialDataJourneys 0.0.3

* `cachedZarrStore(url, md5 =)`: downloads a zipped Zarr store into a
  BiocFileCache once, unzips it beside the archive on first use, and returns
  the store's path. BiocFileCache is in Suggests.
* `xenpancStore()`: the vignette's PDAC store, `XZARR`, from the Open
  Storage Network (2.0 GB zip, MD5-checked) via `cachedZarrStore()`.
* `xenpancReference()`: the vignette's reference, `FullAtlas_3k_Geosketch.rds`
  (262 MB), from the Open Storage Network, cached and MD5-checked.
* `seuratToReference()` needs SeuratObject only, not Seurat. It reads
  layers from the named assay; reading them through the Seurat object made
  SeuratObject rebuild an object saved by an older version, which loads
  Seurat to resolve the `SCTAssay` class of the reference's `SCT` assay.
* `inst/scripts/make-XZARR.md` records the provenance of the `XZARR` store
  used by the `xenpanc` vignette, and `inst/scripts/make-reference.md` that
  of its reference, `FullAtlas_3k_Geosketch.rds`.
* Matrix's coerce methods are imported, so a base-matrix reference converts
  to `dgCMatrix` in a fresh session rather than failing with "no method or
  default for coercing".
* `referencePCA(name =)` refuses a name already used by the cell-type
  labels or any other non-PCA `colData` column; an earlier PCA of the same
  name is still replaced.
* No coercion step. `asSpatialExperiment()` is removed. `rctdSplitTiled()`
  and the audit functions take `table()` of a SpatialData object directly --
  with spatialdataR 1.0.0 a SingleCellExperiment, counts in assay `"X"`,
  coordinates in `reducedDim "spatial"` -- and return an object of the same
  class: the input restricted to fitted cells and shared genes, its assays,
  `colData` and metadata kept, with result columns and a `purified` assay
  added.
* Coordinates are used in the table's intrinsic space (microns for Xenium);
  the store's transformation to `"global"` gives image pixels and is not
  applied.
* `cellTypeQC()` and `ambientGradedEnrichment()` default `assay` to the
  counts assay, `"counts"` or `"X"`.
* `referencePCA()`: principal components of a reference over all genes or
  over a panel, stored as a `colData` matrix column with rotation and
  variance explained in `metadata(ref)$pca`. Comparing the two views shows
  which type distinctions survive restriction to the panel.
* `rctdSplitTiled()` keeps RCTD's per-tile state (sigma from the returned
  object, cross-checked against the log; config; fitted platform effect;
  DE gene lists; type profiles; console log) in `metadata(x)$rctd_tiles`,
  and its remaining per-cell outputs as `rctd_`-prefixed `colData` columns.
* `tileGrid(1, n)` and `tileGrid(n, 1)` no longer fail in `makeTiles()`.
* Nondeterminism is documented. RCTD chooses each tile's `sigma` from a
  random sample of 1,000 cells, so unseeded runs differ slightly (389 of
  217,244 cells changed `spot_class` between two runs). The package sets
  no seed; call `set.seed()` before `rctdSplitTiled()` to reproduce a run.
* Interrupted runs reproduce uninterrupted ones. Each cached tile saves
  `.Random.seed` after its fit; on resume the state left by the last cached
  tile is restored before the next fit (or before returning), so the tiles
  and the caller's stream end where an uninterrupted run would.
* `splitParams(cell_classes=)` refuses names that are not RCTD spot classes,
  so a typo can no longer leave cells silently unpurified. The default stays
  singlet + doublet_certain; add `"doublet_uncertain"` to purify those too.
* SPLIT's "weights do not sum to 1" warning is muffled when the weights are
  within `sqrt(.Machine$double.eps)` of 1 (rounding only); otherwise the
  package warns with the count and largest deviation. Recorded in the journey.
* The SPLIT cache entry is named by a digest of SPLIT's inputs and
  parameters, so changing `splitParams()` or the reference no longer
  returns a stale purification from the same cache directory.

# spatialDataJourneys 0.0.1

First version. Six functions for the recurring sequence -- read, reference,
validate, fit, purify, audit -- and one provenance mechanism shared by all
of them.

Defaults that differ from the underlying tools, each for a measured reason:

* `rctdParams(require_int = FALSE)`: a multi-platform reference carries
  estimated, non-integer counts from its plate-based constituents.
* `rctdParams(max_cores = 2L)`: memory scales with cells per worker, not
  with worker count.
* `splitParams(remove_residual_contamination = TRUE)`: with it `FALSE`,
  purification does not clean singlet cells at all.
* `asSpatialExperiment(space = "intrinsic")`, with `"global"` refused: the
  store's transformation converts microns to image pixels.
