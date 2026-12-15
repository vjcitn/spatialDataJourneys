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

The input was the full Xenium output bundle from that page, unzipped to its
output directory. It was downloaded on 2026-11-27 (file time 13:36) to a
remote host, with a resuming `curl` loop:

```sh
url="https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE_outs.zip"

for attempt in $(seq 1 200); do
  curl -L --fail -C - -O \
       --connect-timeout 30 \
       --speed-limit 10240 --speed-time 30 \
       "$url" && break
  echo "Attempt $attempt stopped; resuming in 10 s..." >&2
  sleep 10
done
```

| | |
|---|---|
| File | `Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE_outs.zip` |
| Size | 9,196,360,921 bytes |
| MD5 | `775ff907a295c4567e5bfa074e89d9c1` (on the download host, after download) |
| Contents | 23 entries, 9,237,149,778 bytes uncompressed |

Its entries are dated 2024-04-02, except `analysis.tar.gz`,
`aux_outputs.tar.gz` and `cell_feature_matrix.tar.gz` (2024-05-03). The
largest are `morphology.ome.tif` (6.25 GB), `transcripts.csv.gz`,
`morphology_focus/morphology_focus_0000.ome.tif` (the only focus image),
`transcripts.zarr.zip` and `transcripts.parquet`. It includes both
`cell_boundaries` and `nucleus_boundaries` (`.parquet` and `.csv.gz`) and
`experiment.xenium` (1,722 bytes).

### The run, from the bundle's `experiment.xenium`

The conversion does not carry `experiment.xenium` into the store; these
fields were read from the bundle's copy.

| field | value |
|---|---|
| `run_name` | Human_Ductal_Adenocarcinoma |
| `run_start_time` | 2024-02-12T22:39:25Z |
| `preservation_method` | ffpe |
| `panel_name` | Xenium Human Immuno-Oncology Profiling (`hImmune_v1`, 380 predesigned targets, 0 custom) |
| `num_cells` | 235,099 |
| `pixel_size` | 0.2125 (µm) |
| `z_step_size` | 3.0 |
| `instrument_sw_version` | 1.9.1.0 |
| `analysis_sw_version` | xenium-2.0.0.10 |
| `analysis_uuid` | 394daee3-0edb-4b22-b7d8-2cf4de747912 |
| `experiment_uuid` | f049c23d-6851-45fb-b091-32cf22e0ff8c |
| `segmentation_stain` | `""` (empty) |
| `morphology_focus_filepath` | morphology_focus/morphology_focus_0000.ome.tif (one channel file) |

So the analysis is Xenium Onboard Analysis 2.0, and no cell-segmentation
stain was used: cell outlines are DAPI-segmented nuclei expanded outward
(measured on 3,000 cells: outline-to-own-nucleus reach median 4.51 µm, 99th
percentile 4.93 µm, consistent with the 5 µm default), split where
expansions meet. They are not membrane boundaries.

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

- The dataset page's exact title and licence terms.
- Whether the bundle's MD5 matches any checksum on the 10x dataset page.
- The arguments passed to `spatialdata_io.xenium()`.
- The Python version, and the versions of anndata, zarr and dask.
- The machine and operating system used.
