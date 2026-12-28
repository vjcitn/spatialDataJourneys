# Provenance of the `XZBREAST5K` store

`XZBREAST5K.zarr` is a SpatialData Zarr store holding a 10x Genomics Xenium
Prime 5K section of FFPE human breast cancer. It is not distributed with
the package, and no getter retrieves it yet.

## Distribution

Not yet published. A zip of the store exists, with `XZBREAST5K.zarr/` as
the archive's single top-level directory:

| | |
|---|---|
| File | `xzbr5k.zip` |
| Size | 2,178,144,443 bytes |
| MD5 | `a8214593fb2c7e6ac8b5d7ff77cd308b` (computed locally on 2026-12-28) |
| Contents | 937 entries; 745 files, 2,965,105,500 bytes uncompressed |
| Zipped | 2026-12-25 |

On 2026-12-28 its members were compared with the unzipped store: the same
745 files at the same sizes.

If it is placed on the Open Storage Network, as `XZARR` was (see
`make-XZARR.md`), record the URL and the object's MD5 here.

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
value was not kept, and the record does not show whether it was compared
with the checksum on the 10x page. The bundle was then unzipped and
deleted, so it cannot be checked again. The evidence that it was intact is
indirect: the unzip and the conversion both finished without error. When
reproducing, compare the MD5 with the 10x page before unzipping:

```sh
md5sum Xenium_Prime_Breast_Cancer_FFPE_outs.zip
unzip -q Xenium_Prime_Breast_Cancer_FFPE_outs.zip -d <Xenium output directory>
```

The bundle's `experiment.xenium` (run name, panel, instrument and analysis
versions, UUIDs) was not read before the bundle was deleted, and the
conversion does not carry it into the store.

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
and `segmentation_method` are new. Every cell was segmented by boundary
stain (ATP1A1, CD45 and E-Cadherin), so outlines are membrane-based rather
than expanded nuclei.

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

- The bundle's MD5, and the value listed on the 10x page.
- The fields of the bundle's `experiment.xenium` (run and panel names,
  instrument and analysis versions, UUIDs).
- The dataset page's exact title and licence terms.
- The Python version, and the versions of anndata, zarr and dask.
- The memory of the remote host, and so the size of machine that the
  default, image-bearing conversion needs.
