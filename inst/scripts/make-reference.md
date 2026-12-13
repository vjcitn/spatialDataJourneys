# Provenance of the reference `FullAtlas_3k_Geosketch.rds`

`FullAtlas_3k_Geosketch.rds` is the single-cell reference used by the
`xenpanc` vignette. It is not distributed with the package;
`xenpancReference()` retrieves it.

## Distribution

A copy is on the Open Storage Network, where downloads carry no egress
charge:

<https://mghp.osn.xsede.org/bir190004-bucket01/BiocXenZarr/FullAtlas_3k_Geosketch.rds>

Uploaded 2026-12-13 from the Drive download described below, unchanged
(MD5 also in the object metadata `x-amz-meta-md5chksum`).
`xenpancReference()` downloads it into a BiocFileCache once, checks the MD5
and returns the path.

## Source

The atlas is the PDAC single-cell atlas of

> Oh K, Yoo YJ, Torre-Healy LA, ..., Moffitt RA (2023). Coordinated
> single-cell tumor microenvironment dynamics reinforce pancreatic cancer
> subtype. *Nature Communications* 14, 5226.
> <https://doi.org/10.1038/s41467-023-40895-6>

which integrates 92 single-cell RNA-seq samples from seven studies. Its
supplementary repository, <https://github.com/rmoffitt/scOh>, links to the
Google Drive folder holding the atlas data:

<https://drive.google.com/drive/folders/1w46CX8D_MQiS45NEgXA1cuoM_qugSkuM>

`FullAtlas_3k_Geosketch.rds` was downloaded from that folder on
2026-12-10 (12:21 UTC); macOS recorded the source as Drive file id
`19ItGdYTvDBc9j1Ui82uqcwthL26bduoK`:

<https://drive.usercontent.google.com/download?id=19ItGdYTvDBc9j1Ui82uqcwthL26bduoK&export=download>

The scOh README does not list it (it lists only the five per-compartment
Seurat objects, `Stroma_Subset2021.rds`, `Myeloid_Subset2021.rds`,
`Lymphocytes_Subset2021.rds`, `Epi_Subset2021.rds`, `Endo_Subset2021.rds`),
but the article does. Its supplementary file
`41467_2023_40895_MOESM9_ESM.xlsx`, a table of the data behind each
figure, gives as the source of Supplementary Figure S4b,c:

| Source | Direct link |
|---|---|
| PDACTrainingSet | `http://pdacr.bmi.stonybrook.edu/scRNA/PDACTrainingSet2021v3.rds` |
| PDACTrainingSet Geosketched | `http://pdacr.bmi.stonybrook.edu/scRNA/FullAtlas_3k_Geosketch.rds` |

So the file is the authors' own 3,000-cell geometric sketch (geosketch) of
the atlas's *training set*, `PDACTrainingSet2021v3`, not of the whole
atlas, despite its name. The Stony Brook host did not respond on
2026-12-13; the Drive copy is the one reachable.

The atlas's dataset metadata (scOh `Supplementary Data/
SupplementaryTable4Metadata.xlsx`, sheet `Condition_Dataset`) against the
sketch:

| Dataset | Atlas, normal-derived | Atlas, tumor-derived | In the sketch |
|---|---|---|---|
| Peng | 51,031 | 9,250 | 2,742 |
| Powers | 0 | 9,250 | 193 |
| Qadir | 3,245 | 0 | 64 |
| Segerstolpe | 50 | 0 | 1 |
| Lin | 0 | 14,926 | 0 |
| Muraro | 3,028 | 0 | 0 |
| Moncada | 0 | 4,278 | 0 |

The three studies absent from the sketch (Lin, Muraro, Moncada; 22,232
cells) are consistent with its being a sketch of the training set, with
those studies held out; the article reports classifier accuracy on
separate discovery and validation sets. That the three are exactly the
held-out ones is inferred, not checked against the training set itself.
The table's Peng row also disagrees with the sketch's own `Condition`
labels: the sketch's Peng cells are 1,871 Tumor and 871 Normal, the
reverse of the table's proportions. Which is right is not settled here.

| | |
|---|---|
| Size | 262,123,520 bytes |
| MD5 | `c52879f2f65eadd0b476116218dc9d49` |
| Local copy dated | 2026-12-10 |

## What the object records about itself

A Seurat object (written by SeuratObject 4.0.2), project name `scTME`. The
commands stored in it (`RunPCA`, Harmony, `RunUMAP`, `FindNeighbors`,
`FindClusters`, all on the `SCT` assay) are timestamped 2021-09-13.

| Assay | Genes | Layers | Notes |
|---|---|---|---|
| `RNA` | 16,972 | `counts`, `data` | `data` is identical to `counts`; values are not all integers; median per-cell total 1,523 |
| `SCT` (active) | 16,362 | `counts`, `data`, `scale.data` | `counts` are integers; 8,000 variable features |

Reductions: `pca`, `harmony`, `umap`. `meta.data` has 59 columns; the
labels used are `CellType1`.

Cells by constituent study (`Dataset`) and label (`CellType1`):

| Dataset | Epithelium | T.Cells | Fibroblast | Endothelium | Myeloid | B.Cells | Plasma | Endocrine | Total |
|---|---|---|---|---|---|---|---|---|---|
| Peng | 1,215 | 414 | 352 | 324 | 253 | 154 | 15 | 15 | 2,742 |
| Powers | 74 | 10 | 57 | 29 | 22 | 0 | 1 | 0 | 193 |
| Qadir | 43 | 5 | 6 | 2 | 6 | 2 | 0 | 0 | 64 |
| Segerstolpe | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| Total | 1,333 | 429 | 415 | 355 | 281 | 156 | 16 | 15 | 3,000 |

`Condition` is Tumor for 2,064 cells (Peng and Powers) and Normal for 936
(Peng, Qadir, Segerstolpe). `Patient` has 41 levels, the Peng samples
being named `peng_T*` and `peng_N*`.

## How the package uses it

`seuratToReference()` reads the counts from the object and builds a plain
`SummarizedExperiment`, labelled by `CellType1`. What matters about this object when using it:

- The `RNA` assay's `data` layer *is* its counts: `NormalizeData` was never
  run on it. Inverting a normalisation that never happened gives values
  around e^42, so `seuratToReference()` detects which layer holds counts
  rather than assuming.
- The `RNA` counts are not all integers, because constituents from
  plate-based platforms carry estimated counts. Hence
  `rctdParams(require_int = FALSE)`.
- Restricted to the 380-gene Xenium panel, per-cell totals fall to a median
  of about 80, against 1,518 over the whole transcriptome, so
  `ref_UMI_min = 25` is used rather than a whole-transcriptome threshold.
- `Endocrine` (15 cells) is dropped with `drop_types = "Endocrine"`,
  leaving seven types.
- The object has two label columns, `CellType1` and `cell_type1`, which
  are not the same thing; `CellType1` is the one used, and `labelCol` has
  no default.

## Limitations

The sketch has only 16 plasma cells, no dendritic, NK or granulocyte
classes, and an undifferentiated `Myeloid` class, and it draws on four of
the atlas's seven studies. Replacing it with the full atlas is an open
item.

## Not yet recorded

- The geosketch parameters (the 3,000-cell target is in the file name;
  the seed and the embedding sketched in are not), and confirmation that
  `PDACTrainingSet2021v3` contains exactly Peng, Powers, Qadir and
  Segerstolpe.
- The data's terms of use; the scOh repository declares no licence.
- Publication references for the constituent studies (Peng, Powers, Qadir,
  Segerstolpe); Oh et al. (2023) cites them, but their Supplementary
  Table 4 gives cell counts only.
