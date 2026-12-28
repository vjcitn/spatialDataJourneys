# The HER2+ breast cancer store (`her2posXenium.zarr`)

`her2posStore()` returns this store. Its provenance is only partly
recorded: the source bundle and the store are both checksummed, but the
conversion was not logged when it was run. What follows separates what was
checked from what is inferred.

## Distribution

| | |
|---|---|
| URL | `https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/her2posbrcaXZarr.zip` |
| Size | 3,731,406,215 bytes |
| MD5 | `ec78ac4ebcbf8afb837767300229130a` |
| Uploaded | 2026-12-28 |
| Contents | 479 files, 4,204,044,298 bytes, under the single top-level directory `her2posXenium.zarr/` |

OSN's `x-amz-meta-md5chksum` header (base64 `7HisTry/ivuDd2cwAikTCg==`)
decodes to the same MD5. The archive's 479 files match a local copy of the
store, the one used for the HER2+ RCTD fits, in name and size.

## Source

The 10x Genomics FFPE human breast cancer dataset,
Replicate 1. It is the preview data of Janesick et al. (2023), *High
resolution mapping of the tumor microenvironment using integrated
single-cell, spatial and in situ analysis*, Nature Communications 14, 8353.

```
https://cf.10xgenomics.com/samples/xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1/Xenium_FFPE_Human_Breast_Cancer_Rep1_outs.zip
```

The local bundle is 9,861,155,708 bytes, the `content-length` the URL
serves, and its MD5 is `7d42a0b232f92a2e51de1f513b1a44fd`. 10x's ETag
(`47e5dffb…-1176`) is a multipart hash and cannot be compared with it.

Its `experiment.xenium` records:

| | |
|---|---|
| run | PREVIEW: Human Breast Cancer, Replicate 1 |
| preservation | FFPE |
| panel | Breast Cancer Tumor Microenvironment (PD_260), 280 predesigned + 33 custom targets |
| cells | 167,780 |
| transcripts per cell | 166.0 |
| instrument | Xenium prototype, software "Development" |
| analysis | Xenium-1.0.1 |
| pixel size | 0.2125 µm |

## Conversion (inferred)

The store's root `zarr.json` records the software that wrote it:
spatialdata-io 0.7.1 with its `xenium` reader, and spatialdata 0.8.0
(SpatialData format 0.2, Zarr v3). Its files are dated 2026-09-25 05:38,
24 minutes after the bundle's 05:14.

A script written later that day for a different purpose keeps the call,
commented out:

```python
import spatialdata_io
sdata = spatialdata_io.xenium("outs")      # "outs": the unzipped bundle
sdata.write("her2posXenium.zarr")
```

These are the reader's defaults. That is consistent with the store's
contents, which include `morphology_focus` and `morphology_mip` among its
images. It is not a record that this exact call produced the store.

## What the store holds

| element | contents | size on disk |
|---|---|---:|
| `images/morphology_focus` | multiscale image | 1.3 GB |
| `images/morphology_mip` | multiscale image | 1.4 GB |
| `points/transcripts` | 42,638,083 transcripts in 8 parquet parts | 1.1 GB |
| `labels` | `cell_labels`, `nucleus_labels` | 102 MB |
| `shapes` | `cell_boundaries`, `nucleus_boundaries` (167,780 each) | 32 MB |
| `tables/table` | 313 genes × 167,780 cells, 32,102,954 counts | 20 MB |

- **Table.** In spatialdataR 1.0.0, `table()` gives a
  `SingleCellExperiment`, with counts in assay `"X"` and 6 `colData`
  columns: `transcript_counts`, `control_probe_counts`,
  `control_codeword_counts`, `total_counts`, `cell_area` and
  `nucleus_area`.
- **Xenium 1.x conventions.** Cells are named `"1"`, `"2"`, …. In the
  transcripts, `cell_id` is int32 and `-1` marks an unassigned transcript.
- **Transcripts.** With spatialdataR 1.0.0, `points()` reads only
  `part.0.parquet` and so shows 6,000,000 of the 42.6 M transcripts; with
  that version, read the whole directory with `arrow::open_dataset()`.
  The Bioconductor devel branch of spatialdataR reads all parts.

## Not recorded

- The command that wrote the store, and the Python environment beyond the
  two versions in `zarr.json`.
- Whether the bundle's MD5 was checked against one published by 10x.
- When the bundle was downloaded, beyond its file date of 2026-09-25.
