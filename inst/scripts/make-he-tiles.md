# Provenance of the H&E tiles in `inst/extdata`

`he_tumour_sheet.jpg` and `he_junction.jpg` are two 250 µm windows of the
10x H&E image of the `xenpanc` section, resampled onto the Xenium micron
frame. The vignette's section "Against the H&E" draws the cell calls over
them. The whole image is not distributed with the package, and nothing in
the package downloads it.

## Source

Published by 10x beside the output bundle described in `make-XZARR.md`:

| File | Size (bytes) | MD5 |
|---|---|---|
| [`..._he_image.ome.tif`](https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE_he_image.ome.tif) | 1,966,703,951 | `949c465bd5dbbfd988ae1f321170e313` |
| [`..._he_imagealignment.csv`](https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE_he_imagealignment.csv) | 127 | `b6da6c0ebf88e2422662d5b3c860d0ff` |

The MD5s are of the local copies used. On 2026-12-15 both URLs returned
these sizes, last modified 13 May 2024; the CSV's ETag equals its MD5
(the TIFF's is a multipart ETag and is not an MD5).

The OME-TIFF is 41,014 x 19,068 RGB, uint8, with 7 pyramid levels, at
0.27377 µm per pixel. The CSV is a 3x3 affine from H&E pixels (column,
row) to Xenium morphology pixels:

```
 0.00298   1.28832    -86.149
-1.28832   0.00298  24630.33
 0         0             1
```

This is a 90° rotation with scale 1.2883 = 0.27377 / 0.2125. Xenium pixels
are 0.2125 µm, so the map lands in the cell table's micron frame. As a check,
the lymphoid follicles in the H&E fall on the B-cell clusters of the calls,
and at 250 µm the Xenium nucleus outlines sit on the haematoxylin-stained
nuclei.

## How the tiles were made

`he_patch.py` (this directory) takes the image and the alignment from
environment variables and stops if either is unset:

```sh
export XENPANC_HE=/path/to/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE_he_image.ome.tif
export XENPANC_HE_ALIGNMENT=/path/to/Xenium_V1_Human_Ductal_Adenocarcinoma_FFPE_he_imagealignment.csv
python3 he_patch.py 9675 9925 4275 4525 0.25 he_tumour_sheet.jpg
python3 he_patch.py 6625 6875 2025 2275 0.25 he_junction.jpg
```

The arguments are x0 x1 y0 y1 in microns and the output resolution in
microns per pixel, so each tile is 1000 x 1000 pixels. Resampling is
nearest-neighbour from the full-resolution level, written as JPEG at
quality 90. The environment was Python 3.12, numpy 1.26.4, tifffile
2024.9.20, zarr 2.18.3 and Pillow 10.4.0, on 2026-12-15. Rerunning the
script reproduced both files byte for byte.

| Tile | Centre (µm) | Bytes | MD5 |
|---|---|---|---|
| `he_tumour_sheet.jpg` | (9800, 4400) | 267,259 | `b9098149956cfd5f90d3f999844979d1` |
| `he_junction.jpg` | (6750, 2150) | 342,833 | `ecb5319789dbea4d73e99fecc884776a` |

The windows were chosen by viewing six candidates. The four not kept were
villi, a lymphoid follicle, tumour glands and desmoplasia.
`tumour_sheet` shows carcinoma, stroma and infiltrate in one frame.
`junction` shows a B/T boundary that the stain does not.

## Not yet recorded

The licence terms of the H&E on the 10x page.
