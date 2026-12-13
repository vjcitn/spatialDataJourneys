# Provenance of the `XZARR` store

`XZARR` is the SpatialData Zarr store used by the `xenpanc` vignette. It is
not distributed with the package; `xenpancStore()` retrieves it.

## Distribution

The store was zipped with `XZARR/` as the archive's single top-level
directory and placed on the Open Storage Network, where downloads carry no
egress charge:

<https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/xen2panc.zarr.zip>

| | |
|---|---|
| Size | 2,047,822,350 bytes |
| MD5 | `8f6f8eeb0a3b30a26c97feffba008199` (object metadata `x-amz-meta-md5chksum`) |
| Uploaded | 2026-11-27 |
| Contents | 429 files, all under `XZARR/` |

`xenpancStore()` downloads it into a BiocFileCache once, checks the MD5,
unzips it beside the cached archive and returns the path of `XZARR`. The
10x bundle below is the original source only; nothing in the package
downloads it.

On 2026-12-13 the archive's members were compared with the local store used
for the 0.0.3 runs: the same 429 files at the same sizes, with the 157 files
under 200 kB identical byte for byte.

## Source

10x Genomics public Xenium dataset: FFPE human ductal adenocarcinoma, Human
Immuno-Oncology Profiling Panel (380 genes in the table). The page title
below is from its URL; check the title, the XOA version and the licence
against the page.

<https://www.10xgenomics.com/datasets/ffpe-human-ductal-adenocarcinoma-data-with-human-immuno-oncology-profiling-panel-1-standard>

The input was the full Xenium output bundle from that page (about 9.2 GB),
unzipped to its output directory.

## Conversion

The output directory was read with the Xenium reader of scverse
spatialdata-io and written as a SpatialData Zarr store:

```python
import spatialdata_io

sdata = spatialdata_io.xenium("<unzipped Xenium output directory>")
sdata.write("XZARR")
```

The reader arguments were not recorded. The snippet above shows the reader
and the write step, not a verified command line.

## What the store records about itself

From `XZARR/zarr.json`:

| Field | Value |
|---|---|
| `spatialdata_io_reader` | `xenium` |
| `spatialdata_io_software_version` | 0.7.2 |
| `spatialdata_software_version` | 0.9.1a1 |
| SpatialData on-disk format | 0.2 |
| Zarr format | 3 |

The local copy's files are dated 2026-12-10, after the zip was uploaded
(2026-11-27), so that date is when it was copied, not when it was written.

Elements, about 2.1 GB in total:

| Element | Size | Notes |
|---|---|---|
| `images/morphology_focus` | 1.3 GB | 5-level pyramid, `s0` to `s4` |
| `labels/cell_labels`, `labels/nucleus_labels` | 63 MB, 51 MB | |
| `points/transcripts` | 618 MB | read by `panelQC()` via `points.parquet` |
| `shapes/cell_boundaries`, `shapes/nucleus_boundaries` | 37 MB each | |
| `tables/table` | 17 MB | AnnData; region `cell_labels`; 380 genes by 235,099 cells |

The table's `obs` columns are `cell_id`, `transcript_counts`,
`control_probe_counts`, `control_codeword_counts`,
`unassigned_codeword_counts`, `deprecated_codeword_counts`,
`total_counts`, `cell_area`, `nucleus_area`, `nucleus_count`, `z_level`,
`region` and `cell_labels`.

## Not yet recorded

- The dataset page's exact title, Xenium Onboard Analysis version (the
  vignette title says XOA 3.0) and licence terms.
- The exact bundle file name, and its size and checksum as downloaded.
- The arguments passed to `spatialdata_io.xenium()`.
- The Python version, and the versions of anndata, zarr and dask.
- The machine and operating system used.
