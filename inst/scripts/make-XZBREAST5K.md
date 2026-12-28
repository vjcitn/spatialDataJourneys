# Provenance of the `XZBREAST5K` store

`XZBREAST5K.zarr` is a SpatialData Zarr store holding a 10x Genomics Xenium
Prime 5K section of FFPE human breast cancer. `xzbreast5kStore()`
retrieves it.

## Distribution

On the Open Storage Network, as a zip with `XZBREAST5K.zarr/` as the
archive's single top-level directory:

| | |
|---|---|
| URL | `https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/xzbr5k.zip` |
| Uploaded | 2026-12-28 |
| File | `xzbr5k.zip` |
| Size | 2,178,144,443 bytes |
| MD5 | `a8214593fb2c7e6ac8b5d7ff77cd308b` (computed locally on 2026-12-28) |
| Contents | 937 entries; 745 files, 2,965,105,500 bytes uncompressed |
| Zipped | 2026-12-25 |

On 2026-12-28 its members were compared with the unzipped store: the same
745 files at the same sizes.

The object OSN serves has the same size, and its `x-amz-meta-md5chksum`
header (base64 `qCFFk/ssfmrItdf/d80wiw==`) decodes to the same MD5.

## Source

10x Genomics public dataset "Xenium Prime FFPE Human Breast Cancer"
(Xenium Onboard Analysis 3.0.0 bundle). Check the page title, the XOA
version and the licence against the page:

<https://www.10xgenomics.com/datasets/xenium-prime-ffpe-human-breast-cancer>

The input was the full Xenium output bundle, about 41 GB, downloaded to a
remote host around 2026-12-25 with a resuming `curl` loop:

```sh
url="https://s3-us-west-2.amazonaws.com/10x.files/samples/xenium/3.0.0/Xenium_Prime_Breast_Cancer_FFPE/Xenium_Prime_Breast_Cancer_FFPE_outs.zip"

for attempt in $(seq 1 200); do
  curl -L --fail -C - -O \
       --connect-timeout 30 \
       --speed-limit 10240 --speed-time 30 \
       "$url" && break
  echo "Attempt $attempt stopped; resuming in 10 s..." >&2
  sleep 10
done
```

The bundle's MD5 was computed on the download host (`md5sum`), but the
value was not kept, and the bundle was then unzipped and deleted.

On 2026-12-28 the bundle was downloaded again, to a Jetstream2 host, for
its metadata:

| | |
|---|---|
| Size | 40,984,132,655 bytes |
| MD5 | `e24cad0528175deb5363985f885f1682` |
| S3 `Last-Modified` | 2024-10-22 17:52:59 GMT |
| S3 `ETag` | `55da97865b7245cf20af1930111ad938-4886` (multipart, not an MD5) |

The size equals the `Content-Length` the URL serves. Since the object has
not changed since 2024-10-22, the bundle the store was converted from in
December 2026 was this same object, provided that download was complete.
That proviso is still checked only indirectly: the unzip and the
conversion both finished without error. When reproducing, compare the MD5
with the value above before unzipping:

```sh
md5sum Xenium_Prime_Breast_Cancer_FFPE_outs.zip
unzip -q Xenium_Prime_Breast_Cancer_FFPE_outs.zip -d <Xenium output directory>
```

### Bundle contents

`unzip -l` of the 2026-12-28 download: 25 entries (24 files and the
`morphology_focus/` directory), 41,189,229,272 bytes uncompressed, all
dated 2024-10-18 21:17-21:20. Sizes in GB (10^9 bytes):

| file | GB | in the store? |
|---|---:|---|
| `morphology.ome.tif` | 24.56 | no (z-stack) |
| `transcripts.zarr.zip` | 3.77 | no (Xenium Explorer format) |
| `morphology_focus/morphology_focus_0001.ome.tif` | 2.65 | no |
| `morphology_focus/morphology_focus_0003.ome.tif` | 2.17 | no |
| `morphology_focus/morphology_focus_0000.ome.tif` | 2.12 | no |
| `morphology_focus/morphology_focus_0002.ome.tif` | 1.71 | no |
| `transcripts.parquet` | 1.66 | yes, as `points/transcripts` |
| `aux_outputs.tar.gz` | 0.70 | no |
| `cells.zarr.zip` | 0.66 | no (Xenium Explorer format) |
| `cell_feature_matrix.tar.gz` | 0.28 | same matrix as the `.h5`, in MEX form |
| `cell_boundaries.csv.gz` | 0.17 | same as the `.parquet` |
| `cell_feature_matrix.zarr.zip` | 0.16 | no (Xenium Explorer format) |
| `nucleus_boundaries.csv.gz` | 0.16 | same as the `.parquet` |
| `analysis.tar.gz` | 0.13 | no |
| `cell_feature_matrix.h5` | 0.09 | yes, as the table |
| `cell_boundaries.parquet` | 0.06 | yes, as `shapes/cell_boundaries` |
| `nucleus_boundaries.parquet` | 0.05 | yes, as `shapes/nucleus_boundaries` |
| `cells.csv.gz` | 0.04 | same as `cells.parquet` |
| `analysis_summary.html` | 0.015 | no |
| `cells.parquet` | 0.014 | yes, as the table's `obs` |
| `analysis.zarr.zip` | 0.006 | no (Xenium Explorer format) |
| `gene_panel.json` | 0.005 | no |
| `metrics_summary.csv` | 2,220 bytes | no |
| `experiment.xenium` | 2,883 bytes | no |

The four `morphology_focus` files, 8.66 GB together, are the images the
conversion left out. Together they are one multi-file OME-TIFF: every
file's OME-XML describes all four channels, and its `TiffData` elements
map channel N to `morphology_focus_000N.ome.tif` by UUID. Read on
2026-12-28 with `xenium-bundle-meta.py`:

| file | channel | name | purpose (OME `MapAnnotation`) |
|---|---:|---|---|
| `morphology_focus_0000.ome.tif` | 0 | DAPI | Nuclear |
| `morphology_focus_0001.ome.tif` | 1 | ATP1A1/CD45/E-Cadherin | Boundary |
| `morphology_focus_0002.ome.tif` | 2 | 18S | Interior - RNA |
| `morphology_focus_0003.ome.tif` | 3 | alphaSMA/Vimentin | Interior - Protein |

Each is 51,265 x 74,945 pixels (log10 of the pixel count = 9.58), uint16,
0.2125 µm per pixel, in 1024 x 1024 tiles compressed with JPEG 2000 (TIFF
compression 34712), with 8 sub-IFDs, so 9 pyramid levels. The HER2+ Rep1
bundle uses the same compression and tiling.

The interior stain of `segmentation_method` therefore has two channels,
18S (RNA) and alphaSMA/Vimentin (protein). The store does not say which,
or whether both, defined a given cell.

### What the bundle records about the run

`inst/scripts/xenium-bundle-meta.py` was run on the 2026-12-28 download,
with `--no-ome`. It took 5 s, and its output (48 MB zipped) is kept
outside the package. The conversion carries none of the following into
the store.

From `experiment.xenium`:

| field | value |
|---|---|
| run name | Xenium Prime + 100g Custom |
| run start | 2024-06-13T21:22:41Z |
| region | Breast_Cancer, FFPE |
| panel | Xenium Human 5K with Cell Typing + HPV-16/18 and SNV Add-on |
| base panel | `hAtlas_v1.1`, Xenium Human 5K Pan Tissue & Pathways, 5,001 targets |
| add-on | 100 targets |
| chemistry | v2; pixel size 0.2125 µm; z step 3.0 µm |
| segmentation stain | Xenium Multi-Tissue Stain (`xenium_cell_segmentation_stains_v1`) |
| analysis | `xenium-3.0.0.15`, file format 5.1.0 |
| instrument | serial and software both "R&D" |
| later processing | `xeniumranger relabel` 3.0.0.17 with `--panel=Xenium_Prime_addon_panel.json` |

The bundle is therefore not raw onboard output: 10x relabelled it with
Xenium Ranger, against the add-on panel definition. `original_analysis_uuid`
(`caabc3a9-…`) differs from `analysis_uuid` (`548c50c8-…`). As 10x
documents `relabel`, it reassigns gene names to codewords from a new panel
file and leaves segmentation as it was. That is how the 100 add-on targets
got their names. The bundle itself does not say what the onboard run
called them.

`gene_panel.json` has 8,456 targets: 5,101 genes, 3,294 deprecated
codewords, 40 negative controls and 21 genomic controls. The store's table
has exactly the 5,101 genes. 15 of the 100 add-on rows are not genes:

- `HPV16-E6`, `HPV16-E7`, `HPV18-E6`, `HPV18-E7`;
- 11 allele-specific probes of the form `Human_<gene>_<variant>_<ALT|WT>:<base>`,
  for CTNNB1 G34E and S33C, FGFR3 D641N and R248H, PIK3CA M1043I and PTEN
  G129E (CTNNB1 G34E has no WT probe).

All 15 are rows of the store's table. No single-cell reference has them,
so a fit against a reference drops them when it intersects genes. They are
available to a per-cell readout outside the fit, such as HPV positivity.

From `metrics_summary.csv`:

| metric | value |
|---|---:|
| cells | 699,110 (2.2% with no transcripts) |
| high-quality decoded transcripts | 80,158,637 (of 92,792,352 decoded) |
| fraction assigned to cells | 0.893 |
| median transcripts per cell | 51 (48 base panel, 3 add-on) |
| median genes per cell | 47 |
| fraction decoded at Q20 | 0.864 (base 0.866, add-on 0.827) |
| negative control probe rate | 0.0014 |
| estimated false positives per cell | 0.15 (3.76 counting genomic controls) |
| cells by boundary / interior stain / nucleus expansion | 100,621 / 555,829 / 42,660 |

The segmentation counts equal those of `segmentation_method` in the
store. The store's 109.4 million transcripts exceed both transcript
counts above, so `points/transcripts` holds detections that neither
counts. Control probes and deprecated codewords are the likely ones, but
this has not been checked against the `feature_name` column.

`analysis.tar.gz` holds 10x's own clustering: graph-based (28 clusters on
683,798 cells, those with transcripts) and k-means for k = 2 to 10, each
with a differential expression table, and a 10-component PCA. It also
holds a UMAP projection, which this package does not use.
`aux_outputs.tar.gz` holds QC images (per-cycle channel images,
background, overview scan) and the field-of-view locations: 356 fields.

## Conversion

A first conversion with the reader's default arguments, which include the
morphology images, failed with an out-of-memory error. The store was then
written without images, and with a single dask worker so that fewer
partitions are in memory at once:

```python
import dask
import spatialdata_io

dask.config.set(scheduler="threads", num_workers=1)

sdata = spatialdata_io.xenium(
    "<unzipped Xenium output directory>",
    morphology_focus=False,
    morphology_mip=False,     # only exists for XOA < 2.0
    aligned_images=False,     # H&E / IF, if present
)
sdata.write("XZBREAST5K.zarr", overwrite=True)
```

This is the command as run, with the directory paths replaced by
placeholders.

**The store has no images, as a memory workaround, not an analytic
choice.** RCTD, SPLIT and the QC functions need only the table, the
transcripts and the boundaries. Views of the section have no stain or H&E
beneath them. To add images:

- the morphology images come only inside the outs bundle, so the 41 GB
  download would have to be repeated;
- the post-Xenium H&E is a separate, smaller download on the dataset page;
- to avoid a second out-of-memory failure, read the images in a pass of
  their own, with the other elements turned off, and write them with
  `write_element()` into a `cp -cR` copy of the store, never into the
  original.

Do not simply turn the image flags back on in the call above on a machine
of the same size.

## What the store records about itself

From `XZBREAST5K.zarr/zarr.json`:

| Field | Value |
|---|---|
| `spatialdata_io_reader` | `xenium` |
| `spatialdata_io_software_version` | 0.7.2 |
| `spatialdata_software_version` | 0.9.1a1 |
| SpatialData on-disk format | 0.2 |
| Zarr format | 3 |

The local copy's files are dated 2026-12-25, the day of the conversion.

Elements, about 2.8 GB in total:

| Element | Size | Notes |
|---|---|---|
| `labels/cell_labels`, `labels/nucleus_labels` | 204 MB, 165 MB | 5-level pyramids; `s0` is 74,945 by 51,265 pixels |
| `points/transcripts` | 2.1 GB | 109,411,890 transcripts in 16 parquet files, `part.0` to `part.15` |
| `shapes/cell_boundaries` | 113 MB | 699,110 polygons |
| `shapes/nucleus_boundaries` | 113 MB | 701,534 polygons |
| `tables/table` | 118 MB | AnnData; region `cell_labels`; 5,101 genes by 699,110 cells |

The coordinate transforms are those of `XZARR`: the points and shapes are
in microns, with a single scale of 4.706 (1/0.2125) to `"global"`, and the
labels are identity-mapped, so `"global"` is image pixels.

### The table

The 5,101 genes are 5,001 from the predesigned Xenium Prime 5K panel and
100 custom genes (`AGR2`, `AIF1`, `AQP1`, `BGN`, ...). The table has no
control features. Through spatialdataR 1.0.0, `table(sd)` is a
`SingleCellExperiment` with counts in assay `"X"` and coordinates in
`reducedDim "spatial"`, as for `XZARR`.

The `obs` columns are `cell_id`, `transcript_counts`,
`control_probe_counts`, `genomic_control_counts`,
`control_codeword_counts`, `unassigned_codeword_counts`,
`deprecated_codeword_counts`, `total_counts`, `cell_area`,
`nucleus_area`, `nucleus_count`, `segmentation_method`, `region`,
`z_level` and `cell_labels`. Compared with `XZARR`, `genomic_control_counts`
and `segmentation_method` are new. It records three methods:

| `segmentation_method` | cells |
|---|---:|
| Segmented by interior stain (18S) | 555,829 |
| Segmented by boundary stain (ATP1A1+CD45+E-Cadherin) | 100,621 |
| Segmented by nucleus expansion of 5.0µm | 42,660 |

So 94% of outlines come from a stain rather than from expanded nuclei.

The table holds 71,568,330 counts. Its cells are shallow:

| | value |
|---|---|
| counts per cell, median (IQR) | 49 (16 to 116) |
| genes per cell, median | 46 |
| cells with 0 counts | 15,312 |
| cells with fewer than 25 counts | 224,693 (32%) |
| cell area, median (5th to 95th percentile) | 48.5 µm² (14.9 to 170.5) |

### The transcripts

| `codeword_category` | transcripts |
|---|---|
| `predesigned_gene` | 87,146,596 |
| `deprecated_codeword` | 16,499,434 |
| `custom_gene` | 5,645,756 |
| `negative_control_codeword` | 77,076 |
| `genomic_control_probe` | 17,892 |
| `unassigned_codeword` | 14,370 |
| `negative_control_probe` | 10,766 |

Gene transcripts assigned to cells number 82,144,903, compared with
71,568,330 counts in the table. The table comes from 10x's own cell-by-gene
matrix, not from a recount, and the difference is probably the
quality filter (93,254,842 of all transcripts have `qv` >= 20). This has
not been checked.

**spatialdataR 1.0.0 reads only `part.0.parquet`.** Its `readPoint()`
hard-codes that file, so `points(sd)` shows 6,838,688 of the 109,411,890
transcripts, without warning. `XZARR` is split into 6 files the same
way. This is fixed in the Bioconductor devel branch of spatialdataR;
it applies to 1.0.0 only. `panelQC()` and `inst/scripts/viz/section_tx.R`
open the whole `points.parquet` directory with `arrow::open_dataset()`
and are not affected in either version.

## Not yet recorded

- A checksum published by 10x, if the dataset page lists one, to compare
  with the MD5 above.
- The dataset page's exact title and licence terms.
- The Python version, and the versions of anndata, zarr and dask.
- The memory of the remote host, and so the size of machine that the
  default, image-bearing conversion needs.
