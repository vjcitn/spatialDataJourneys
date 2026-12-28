# The HER2+ breast cancer store, Replicate 2 (`her2posRep2.zarr`)

`her2posRep2Store()` returns this store.
Replicate 2 of the 10x FFPE human breast cancer preview data, a technical
replicate of `her2posStore()`'s Replicate 1: another section of the same
biopsy. Unlike Replicate 1's store, this one was built by a recorded
run of `inst/scripts/stores/xenium-to-store.R`. The figures below come
from the `provenance.md` that run wrote, except the whole-script wall
time (from `/usr/bin/time -v`) and GEO's `Content-Length`.

## Distribution

| | |
|---|---|
| URL | `https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/her2posRep2.zarr.zip` |
| Size | 3,316,128,838 bytes |
| MD5 | `1b173f8cceb443d4abaefdb997a1090a` |
| Uploaded | 2026-12-28 |
| Contents | 473 files, 3,669,288,883 bytes, under the single top-level directory `her2posRep2.zarr/` |

The script checked that the archive lists all 473 store files, each at its
size in the store. OSN's `x-amz-meta-md5chksum` header (base64
`Gxc/jM60Q9Srrv25l6EJCg==`) decodes to the same MD5. On 2026-12-28
`her2posRep2Store()` downloaded it, checked the MD5 and unzipped it in
3.9 min, and spatialdataR 1.0.0 read the store.

## Source

Janesick et al. (2023), *High resolution mapping of the tumor
microenvironment using integrated single-cell, spatial and in situ
analysis*, Nature Communications 14, 8353; GEO sample GSM7780154.

```
https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7780nnn/GSM7780154/suppl/GSM7780154_Xenium_FFPE_Human_Breast_Cancer_Rep2_outs.zip
```

Downloaded 2026-12-28. It is 8,485,773,704 bytes, the `Content-Length` GEO
serves, and its MD5 is `d266097b3550b721cabbed942f88538d`. GEO publishes no
checksum to compare that MD5 with.

Its `experiment.xenium` records:

| | |
|---|---|
| run | PREVIEW: Human Breast Cancer |
| panel | `hBreast_320g` (Replicate 1's file names it "Breast Cancer Tumor Microenvironment"; the two tables have the same 313 genes in the same order) |
| cells | 118,752 |
| analysis | Xenium-1.0.1 |

## Conversion

`xenium-to-store.R` ran on 2026-12-28 from 16:46:19 to 16:51:23 UTC, on
Linux x86_64 with 4 CPUs (Jetstream2). It made one Python call:

```python
sdata = spatialdata_io.xenium(bundle)   # all defaults
sdata.write(out)
```

| | |
|---|---|
| spatialdata-io | 0.7.2 |
| spatialdata | 0.9.1a1 |
| zarr | 3.4.2 |
| dask | 2026.11.0 |
| anndata | 0.13.4 |
| xarray | 2026.9.0 |
| numpy | 2.5.5 |
| pandas | 3.1.1 |
| pyarrow | 26.0.1 |
| tifffile | 2026.11.26 |
| read / write | 12 s / 132 s |
| peak RSS (Python) | 5.6 GB |
| wall time, whole script | 5 min 13 s |

The z-stack `morphology.ome.tif` and `transcripts.csv.gz` were not
extracted, since `xenium()` reads neither.

## What the store holds

Images `morphology_focus` and `morphology_mip`; labels `cell_labels` and
`nucleus_labels`; points `transcripts`; shapes `cell_boundaries` and
`nucleus_boundaries`. The table, in spatialdataR, is a
`SingleCellExperiment` of 313 genes × 118,752 cells with 23,171,103
counts, and the same 6 `colData` columns as Replicate 1's. With
spatialdataR 1.0.0, `points()` reads only `part.0.parquet`, so shows
6,000,000 of the 32.0 M transcripts; read the whole directory with
`arrow::open_dataset()`, summing row groups as above.

The script checked the store against the bundle's own files:

| check | store | bundle |
|---|---:|---:|
| cells in the table vs `num_cells` in `experiment.xenium` | 118,752 | 118,752 |
| cells in the table vs rows of `cells.parquet` | 118,752 | 118,752 |
| transcripts vs rows of `transcripts.parquet` | 31,997,227 | 31,997,227 |
| cell boundaries vs cells in `cell_boundaries.parquet` | 118,752 | 118,752 |

Transcript rows are summed over parquet row groups. Xenium 1.0.1's
`transcripts.parquet` was written by fastparquet 1.0.0, and in Replicate 1
its footer total (1,000,000) disagrees with its row groups (42,638,083).

The Xenium 1.x conventions of Replicate 1's store apply here too: cells
are named `"1"`, `"2"`, …, and in the transcripts `cell_id` is int32, with
`-1` marking an unassigned transcript.

## To rebuild

```
SDJ_SDIO_PY=/path/to/python-with-spatialdata-io \
Rscript inst/scripts/stores/xenium-to-store.R \
    --zip GSM7780154_Xenium_FFPE_Human_Breast_Cancer_Rep2_outs.zip \
    --workdir NEW_DIR --store her2posRep2.zarr \
    --source-url https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7780nnn/GSM7780154/suppl/GSM7780154_Xenium_FFPE_Human_Breast_Cancer_Rep2_outs.zip
```

A rebuild gives a zip with a different MD5, because zip entries carry file
times. When Replicate 1 was rebuilt this way, on 2026-12-28, its table
(genes, cells, counts, colData, coordinates) was identical to the store's.
