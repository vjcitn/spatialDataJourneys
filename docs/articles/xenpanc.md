# A Xenium XOA 2.0 example, pancreatic cancer (PDAC)

``` r

library(spatialDataJourneys)
```

## 1. The store

`XZARR` is a SpatialData Zarr store made from 10x Genomics’ public
Xenium dataset of FFPE human ductal adenocarcinoma, run on the Human
Immuno-Oncology Profiling Panel. The full output bundle, about 9.2 GB,
was converted with the Xenium reader of scverse spatialdata-io (0.7.2,
spatialdata 0.9.1a1). `inst/scripts/make-XZARR.md` records the source
URL, the conversion, what the store says about itself, and what was not
recorded.

[`xenpancStore()`](https://github.com/vjcitn/spatialDataJourneys/reference/xenpancStore.md)
fetches the zipped store (2.0 GB) from the Open Storage Network, with no
egress charge, caches it with BiocFileCache, unzips it there on first
use and returns its path. It checks the archive’s MD5. Later calls reuse
the cache.

``` r

library(spatialdataR)
xzarr <- xenpancStore()
sd <- readSpatialData(xzarr, images = FALSE, labels = FALSE,
                      shapes = FALSE, points = FALSE)
spe <- table(sd)
spe
```

The table is the section: a `SingleCellExperiment` with 380 panel genes
by 235,099 cells, counts in assay `"X"` and cell coordinates in
`reducedDim(spe, "spatial")`, as AnnData stores them. Nothing in this
package converts it; every function finds the counts and coordinates
where they are, and the result keeps the table’s class and its per-cell
`colData` (`transcript_counts`, `nucleus_count`, …).

Coordinates are left in their intrinsic space. For a Xenium store the
transformation to `"global"` is a scale of 4.706, which is `1 / 0.2125`
– the reciprocal of the pixel size – so `"global"` is image pixels while
the intrinsic coordinates are already microns. Applying it rescales
every distance the fit depends on, silently.
[`CTunit()`](https://helenalc.github.io/spatialdataR/reference/CTutils.html)
does not help, since it returns the NGFF placeholder `"unit"`; the
giveaway is the scale factor itself. No transformation is applied.

## 2. The reference

`FullAtlas_3k_Geosketch.rds` is the authors’ 3,000-cell geosketch of the
training set of the PDAC single-cell atlas of Oh et al. (2023, *Nature
Communications* 14, 5226) – not, despite its name, of the whole atlas –
downloaded from the Google Drive folder linked from the atlas’s
repository, <https://github.com/rmoffitt/scOh>. Most of its cells come
from the Peng PDAC data, with smaller contributions from three other
studies.
[`xenpancReference()`](https://github.com/vjcitn/spatialDataJourneys/reference/xenpancReference.md)
fetches it (262 MB) from the Open Storage Network into the
BiocFileCache, checks its MD5 and returns its path.
`inst/scripts/make-reference.md` records its checksum, contents and what
is not recorded about how it was made.

``` r

ref <- seuratToReference(xenpancReference(),
                         labelCol = "CellType1", drop_types = "Endocrine")
journey(ref)
```

Two traps here. An `SCTransform`’d object usually never had
`NormalizeData` run on its RNA assay, so its `data` layer may simply
*be* the counts; inverting a normalisation that never happened gives
values around `e^42`, which passes every downstream check. And an object
often carries several label columns at different granularities –
`CellType1` and `cell_type1` were not the same thing in the reference
above – so `labelCol` has no default.

## 3. Before fitting

``` r

validateReference(ref, panel = rownames(spe))
auditPanelCoverage(ref, panel = rownames(spe))
```

`validateReference` is the cheapest insurance in the package. A
reference restricted to a targeted panel has per-cell totals one to two
orders of magnitude below its whole-transcriptome totals, so a depth
threshold chosen for the latter removes most of it. The resulting “need
a minimum of N cells for each cell type” error appears when the first
tile is fitted, which can be twenty minutes in; here it appears in
seconds, with a table of what each threshold costs.

`auditPanelCoverage` answers a different question: which cell types the
panel can distinguish at all. Types ranking lowest will still be called
– deconvolution assigns every cell to something – but their abundances
should not be interpreted.

### The reference seen through the panel

The fit never sees the reference’s whole transcriptome, only the genes
it shares with the panel. A principal component analysis of the
reference computed both ways shows what that restriction costs:

``` r

ref <- referencePCA(ref, name = "PCA")
ref <- referencePCA(ref, genes = rownames(spe), name = "PCA_panel")
journey(ref)
```

Each call normalises over the genes it uses – so the panel view is not
distorted by depth in genes the panel does not measure – and stores the
components as a `colData` matrix column, with the rotation and variance
explained in `metadata(ref)$pca`. The reference stays a plain
`SummarizedExperiment`.

Seven types are too many to tell apart by colour in a single scatter, so
each is highlighted in turn, with the mean silhouette width on the first
ten components as a summary of how well it separates from the rest:

``` r

lab <- factor(SummarizedExperiment::colData(ref)$cell_type)
views <- c(PCA = "All genes", PCA_panel = "Panel genes")
sil <- sapply(names(views), function(nm) {
    x <- SummarizedExperiment::colData(ref)[[nm]][, 1:10]
    s <- cluster::silhouette(as.integer(lab), dist(x))
    tapply(s[, "sil_width"], lab, mean)
})
op <- par(mfrow = c(2, nlevels(lab)), mar = c(1.2, 1.2, 1.8, 0.4),
          oma = c(1.5, 3.5, 1.5, 0), tcl = -0.2, mgp = c(1, 0.2, 0),
          col.axis = "#5f5e5a", fg = "#b4b2a9")
for (nm in names(views)) {
    x <- SummarizedExperiment::colData(ref)[[nm]]
    pv <- S4Vectors::metadata(ref)$pca[[nm]]$percent_var
    for (t in levels(lab)) {
        hit <- lab == t
        plot(x[!hit, 1:2], pch = 16, cex = 0.3, col = "#d3d1c7",
             xlim = range(x[, 1]), ylim = range(x[, 2]),
             xlab = "", ylab = "", cex.axis = 0.6, las = 1)
        points(x[hit, 1:2], pch = 16, cex = 0.35, col = "#2a78d6")
        title(sprintf("%s (n=%d), sil %.2f", t, sum(hit), sil[t, nm]),
              cex.main = 0.75, font.main = 1, col.main = "#1f1e1b")
        if (t == levels(lab)[1])
            mtext(sprintf("%s\nPC2 (%.1f%%)", views[nm], pv[2]),
                  side = 2, line = 1.6, cex = 0.6, col = "#1f1e1b")
        mtext(sprintf("PC1 (%.1f%%)", pv[1]), side = 1, line = 0.9,
              cex = 0.45, col = "#5f5e5a")
    }
}
par(op)
```

![](figures/xenpanc-reference-pca.png)

Reference PCA, each type highlighted against the others: whole
transcriptome (top) and the 375 of the panel’s 380 genes that are in the
reference (bottom).

Three things are visible, and each bears on the fit.

The panel keeps the reference’s type structure. Silhouette widths are
essentially unchanged by restricting 16,972 genes to the 375 the panel
shares with the reference (Endothelium 0.35 and 0.36, B cells 0.40 and
0.38, Myeloid 0.17 and 0.21), and the panel concentrates variance into
fewer components, PC1 explaining 9.1% rather than 5.6%. At the level of
the reference, restriction to the panel costs little; what it cannot
show is how the same types look in segmented spatial cells, which is
what the audits in section 6 are for.

Epithelium is not one population. Its silhouette is near zero in both
views, and over the whole transcriptome it splits into two
well-separated clusters with a few cells among the fibroblasts. At 1,333
cells it is nearly half the reference, under one coarse label, so the
epithelial profile the fit uses is an average over distinct states.

Biplots name the genes behind these separations. Each panel draws arrows
for the 12 genes with the longest loadings in its plane. The first panel
is the PC1-PC2 plane of the figure above. The second replaces PC2 with
PC3, because PC3 is the component that splits Epithelium: the two
clusters’ centres differ by about 4 units on PC3 and hardly at all on
PC2. Each epithelial cluster is labelled at its own median, since a
single Epithelium median would fall in the gap between them. The
clusters are found with
[`kmeans()`](https://rdrr.io/r/stats/kmeans.html), which has a random
start, so the chunk sets a seed before calling it:

``` r

library(ggplot2)
pm <- S4Vectors::metadata(ref)$pca$PCA
x <- SummarizedExperiment::colData(ref)$PCA
types <- c("Epithelium", "Fibroblast", "Endothelium", "Myeloid",
           "T.Cells", "B.Cells", "Plasma")
lab <- factor(SummarizedExperiment::colData(ref)$cell_type, levels = types)
pal <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
                  "#e87ba4", "#008300", "#4a3aa7"), types)
## kmeans has a random start: seed it here, before the call
set.seed(20261212)
ep <- lab == "Epithelium"
km <- kmeans(x[ep, 1:3], 2, nstart = 10)
grp <- as.character(lab)
grp[ep] <- ifelse(km$cluster == which.max(km$centers[, 1]),
                  "Epithelium (PC1+)", "Epithelium (PC3-)")

biplotPanel <- function(ch, ngenes = 12) {
    ## the genes with the longest loadings in this plane
    L <- pm$rotation[, ch]
    top <- names(sort(sqrt(rowSums(L^2)), decreasing = TRUE))[seq_len(ngenes)]
    pc <- structure(list(x = x, rotation = pm$rotation[top, , drop = FALSE],
                         sdev = apply(x, 2, sd), center = FALSE,
                         scale = FALSE), class = "prcomp")
    p <- ggbiplot::ggbiplot(pc, choices = ch, scale = 0, groups = lab,
                            geom.var = "arrow", var.factor = 3,
                            point.size = 0.7, alpha = 0.35,
                            vector.args = list(color = "#5f5e5a",
                                               linewidth = 0.45)) +
        scale_shape_manual(values = rep(16, 7), guide = "none")
    ## gene names at the arrow tips and cell types at their medians, in one
    ## repel layer so that neither can cover the other
    tips <- NULL
    for (i in seq_along(p$layers)) {
        d <- ggplot2::layer_data(p, i)
        if (all(c("xend", "yend") %in% names(d)) && nrow(d) == length(top))
            tips <- data.frame(label = top, a = d$xend, b = d$yend,
                               face = "plain")
    }
    cen <- data.frame(label = sort(unique(grp)),
                      a = tapply(x[, ch[1]], grp, median),
                      b = tapply(x[, ch[2]], grp, median), face = "bold")
    p + ggrepel::geom_text_repel(data = rbind(tips, cen),
                                 aes(a, b, label = label, fontface = face),
                                 inherit.aes = FALSE, size = 3.2,
                                 color = "#1f1e1b", bg.color = "#fcfcfb",
                                 bg.r = 0.15, min.segment.length = 0.3,
                                 segment.color = "#b4b2a9", seed = 1) +
        scale_color_manual(values = pal, name = NULL) +
        labs(x = sprintf("PC%d (%.1f%%)", ch[1], pm$percent_var[ch[1]]),
             y = sprintf("PC%d (%.1f%%)", ch[2], pm$percent_var[ch[2]])) +
        theme_minimal(base_size = 11) +
        theme(panel.grid.minor = element_blank(),
              panel.grid.major = element_line(color = "#ecebe6"),
              axis.text = element_text(color = "#5f5e5a"),
              legend.position = "bottom") +
        guides(color = guide_legend(nrow = 1,
                                    override.aes = list(size = 3, alpha = 1)))
}
p <- patchwork::wrap_plots(biplotPanel(c(1, 2)), biplotPanel(c(1, 3)),
                           guides = "collect") &
    theme(legend.position = "bottom")
p
```

![](figures/xenpanc-reference-biplot.png)

Biplots of the whole-transcriptome reference PCA, PC1 against PC2 (left)
and PC1 against PC3 (right), with arrows for the 12 genes loading most
heavily in each plane.

In the first panel, PC1 runs from immune and housekeeping genes (B2M,
CD74) to normal ductal genes (FXYD2, SLC4A4, ANXA4, CLU), and PC2 is a
stromal axis (IGFBP7, MT2A, SPARC, MGP, LGALS1, VIM) shared by
fibroblasts and endothelium.

In the second panel the epithelium separates. The PC1+ cluster (724
cells) expresses the normal ductal genes FXYD2, SLC4A4, CFTR and CLU
together with acinar enzymes (PRSS1, CTRB1, CLPS). The PC3- cluster (609
cells) expresses KRT19, S100A6, TFF1, LCN2, CEACAM6 and MUC1, a
classical-subtype tumour profile. INS is detected in 93% of PC1+ and 55%
of PC3- cells, more likely carry-over from islets or ambient RNA than
real expression in exocrine cells. Of these genes only CEACAM6 is on the
panel, and none of the 12 arrow genes in the second panel is (of the
first panel’s, IGFBP7 and CD74 are). The fit therefore uses one
Epithelium profile averaging normal duct and tumour, and the panel
offers little with which to tell them apart.

The lymphoid types – T, B and plasma cells – overlap on the first two
components in both views and separate only on later ones. Plasma, at 16
cells, is too thin to carry a stable profile; this is one of the reasons
to replace this 3,000-cell sketch with the full atlas.

## 4 and 5. Fit and purify

``` r

set.seed(20261212)   # RCTD samples cells to choose sigma; see below
res <- rctdSplitTiled(spe, ref,
                      tiles = tileGrid(6L, 4L),
                      rctd  = rctdParams(ref_UMI_min = 25),
                      split = splitParams(),
                      cache = tileCache("cache"))
S4Vectors::metadata(res)$tiles
```

The fit is not deterministic, and the
[`set.seed()`](https://rdrr.io/r/base/Random.html) above is what makes
it repeatable. For each tile, RCTD chooses `sigma`, the overdispersion
that selects its likelihood table, from a random sample of 1,000 cells,
drawn from R’s random number stream. Without a seed, two runs on this
section chose the same `sigma` in 9 of 24 tiles, where no cell changed
class, and values 0.01–0.06 apart in the other 15, where 389 of 217,244
cells changed `spot_class`. Small, but not zero, and enough to make a
re-run disagree with a published table. The package never sets a seed
itself; it belongs in the script, next to the call. Each cached tile
also saves the state of the random number stream after its fit, and a
resumed run restores it, so an interrupted run reproduces an
uninterrupted one with the same seed.

Tiling is not an optimisation. Peak memory scales with cells per worker,
not with the number of workers: eight workers on tiles of around 10,000
cells reached 25 GB resident on a 32 GB machine and began thrashing,
while two workers peaked at 2 GB. Hence `max_cores = 2` as a default.

Each tile is written with write-then-rename and skipped on re-run, so a
multi-hour fit survives interruption. The tiles and the pooled fit are
kept under `cache/rctd_<digest>`, named by a digest of the section, the
reference, the tiling and the RCTD parameters, so changing any of them
starts a new fit instead of silently resuming an old one; the SPLIT
result is keyed the same way. A second run of this vignette with the
cache in place reads everything back in seconds. The per-tile `sigma` is
in `metadata(res)$tiles`, read from the fitted object and cross-checked
against RCTD’s console output, which builds differ on where they print.
The rest of RCTD’s per-tile state – its configuration, the fitted
platform effect, the differentially expressed gene lists, and the log of
the sigma search – is in `metadata(res)$rctd_tiles`.

The cache is for resuming work, not for sharing it. The result itself is
published:
[`xenpancResult()`](https://github.com/vjcitn/spatialDataJourneys/reference/xenpancResult.md)
fetches the object this call returned (54 MB, from the Open Storage
Network, cached and MD5-checked), so the auditing below can run without
the fit. `inst/scripts/make-result.md` records how it was made.

``` r

res <- readRDS(xenpancResult())
```

## Looking at the calls

A map of the calls shows whether they make anatomical sense. A crop is
enough, and the cheap way to make one is to crop the element needed, not
the whole `SpatialData` object: `crop(sd, bb)` also slices the image
pyramid, both label arrays and 618 MB of transcripts. Cropping the cell
boundaries alone takes about a second.

The box below is in the `"global"` space, image pixels, which is how a
region read off the morphology image is specified.
[`crop()`](https://helenalc.github.io/spatialdataR/reference/crop.html)
selects in that space and returns the boundaries in their intrinsic
space, microns, the space of the fitted coordinates; here x from 2,550
to 4,675 and y from 2,125 to 4,250 µm, 33,375 cells.

``` r

library(sf)
cb <- readShape(file.path(xzarr, "shapes/cell_boundaries"))
bb <- st_bbox(c(xmin = 12000, xmax = 22000, ymin = 10000, ymax = 20000))
cells <- st_as_sf(data(crop(cb, bb, j = "global")))
nb <- readShape(file.path(xzarr, "shapes/nucleus_boundaries"))
nuclei <- st_as_sf(data(crop(nb, bb, j = "global")))
c(cells = nrow(cells), nuclei = nrow(nuclei))
```

Each cell gets one call. Singlets and certain doublets are shown by
their first type; uncertain doublets, cells RCTD rejected, and cells too
shallow to fit (absent from `res`) each get a grey, so colour always
means a confident type. The hover text gives the cell, its class, and
its best two-type split, from `rctd_weights_unconfident`. Not from
`weights`: those are RCTD’s doublet-mode weights, in which a singlet’s
(and an uncertain doublet’s) single weight is 1 by construction, a
certain doublet’s two weights sum to 1, and a reject’s are all 0.

``` r

i <- match(cells$cell_id, colnames(res))
sc <- res$spot_class[i]
cells$call <- ifelse(is.na(i), "not fitted",
              ifelse(sc %in% c("singlet", "doublet_certain"), res$first_type[i],
              ifelse(sc == "doublet_uncertain", "uncertain", "rejected")))
## Okabe-Ito for the types; greys for the three kinds of no confident call
pal <- c(B.Cells = "#E69F00", Endothelium = "#56B4E9", Epithelium = "#009E73",
         Fibroblast = "#F0E442", Myeloid = "#0072B2", Plasma = "#D55E00",
         T.Cells = "#CC79A7", uncertain = "#555555", rejected = "#999999",
         `not fitted` = "#DDDDDD")
cells$call <- factor(cells$call, levels = names(pal))
table(cells$call)
wu <- res$rctd_weights_unconfident
pair <- function(type) wu[cbind(i, match(type, colnames(wu)))]
cells$hover <- sprintf("%s<br>%s<br>%s %.2f + %s %.2f",
                       cells$cell_id, ifelse(is.na(i), "not fitted", sc),
                       res$first_type[i], pair(res$first_type[i]),
                       res$second_type[i], pair(res$second_type[i]))
## image orientation: y increases downwards, as in the morphology image
cells <- st_set_geometry(cells, st_geometry(cells) * matrix(c(1, 0, 0, -1), 2))
```

The whole crop, one point per cell at its centroid. A polygon per cell
here would make a 100 MB page; points in WebGL make a few MB.

``` r

library(ggplot2)
library(plotly)
xy <- st_coordinates(st_centroid(st_geometry(cells)))
pts <- data.frame(x = xy[, 1], y = xy[, 2], call = cells$call,
                  hover = cells$hover)
p <- ggplot(pts, aes(x, y, colour = call, text = hover)) +
    geom_point(size = 0.6) +
    scale_colour_manual(values = pal, drop = FALSE) +
    scale_y_continuous(labels = function(b) -b) +
    coord_equal() +
    labs(colour = NULL, x = "x (µm)", y = "y (µm)") +
    theme_minimal()
toWebGL(ggplotly(p, tooltip = "text"))
```

Then a 250 µm window at the cell boundaries, simplified to 0.5 µm, which
halves the page’s size without visibly changing any outline. It is
centred on the lymphoid aggregate at (3,600, 3,200) µm. Cell outlines
are drawn in white and nucleus outlines in black, so the margin each
cell was given around its nucleus is visible.

``` r

ctr <- c(3600, -3200); h <- 125
win <- st_as_sfc(st_bbox(c(xmin = ctr[1] - h, xmax = ctr[1] + h,
                           ymin = ctr[2] - h, ymax = ctr[2] + h)))
zoom <- st_simplify(cells[lengths(st_intersects(cells, win)) > 0, ],
                    dTolerance = 0.5)
nuc <- st_set_geometry(nuclei, st_geometry(nuclei) * matrix(c(1, 0, 0, -1), 2))
nuc <- st_simplify(nuc[lengths(st_intersects(nuc, win)) > 0, ],
                   dTolerance = 0.5)
p <- ggplot() +
    geom_sf(data = zoom, aes(fill = call, text = hover),
            colour = "white", linewidth = 0.15) +
    geom_sf(data = nuc, fill = NA, colour = "black", linewidth = 0.2) +
    scale_fill_manual(values = pal, drop = FALSE) +
    scale_y_continuous(labels = function(b) -b) +
    labs(fill = NULL, x = "x (µm)", y = "y (µm)") +
    theme_minimal()
ggplotly(p, tooltip = "text")
```

Neighbouring outlines meet in straight lines because they are not
membranes. In this crop the farthest point of a cell’s outline lies at
most 4.93 µm from its nucleus for 99% of cells, and between 4.5 and 5.5
µm for half of them: the cells are nuclei expanded by about 5 µm, split
halfway where two expansions meet. That is the last of Xenium’s three
segmentation modes, used when no cell-boundary or interior stain
applies: “nuclear expansion by a fixed distance (5 µm since v2.0,
previously 15 µm), or until another boundary is encountered”
([Segmentation](https://bioconductor.org/books/release/OSTA/pages/img-segmentation.html)
chapter of *Orchestrating Spatial Transcriptomics Analysis with
Bioconductor*; Crowell, Dong et al., *bioRxiv* 2025,
[doi:10.1101/2025.11.20.688607](https://doi.org/10.1101/2025.11.20.688607)).
This run used no such stain: its `experiment.xenium` has an empty
`segmentation_stain` and analysis version `xenium-2.0.0.10` (see
`inst/scripts/make-XZARR.md`). Where cells are packed, every mask abuts
its neighbours and can collect some of their transcripts, a plausible
source of some doublet calls and of the ambient signal tested below. The
same chapter’s “Spatial bleeding” section summarizes how such mixing
distorts downstream analysis.

The crop holds fibroblast-rich stroma, epithelial glands with plasma
cells between them, and a lymphoid aggregate of B and T cells. Comparing
it with the morphology image is the next check.

### Against the H&E

10x publishes an H&E image of the same section, taken after the Xenium
run, with a 3x3 affine alignment to the morphology image. Both are 10x
downloads beside the output bundle, not part of the store; the image is
2 GB. Two 250 µm windows of it, resampled onto the micron frame at 0.25
µm per pixel, are in the package, made by `inst/scripts/he_patch.py` as
recorded in `inst/scripts/make-he-tiles.md`. Seen at low power, the
section has a band of duodenal villi along the top (the epithelium there
is CEACAM6-negative and expresses CDX2, REG4 and TFF3), invasive
carcinoma in desmoplastic stroma over the right two-thirds, and stroma
with lymphoid follicles on the left. The crop above is mostly villi,
submucosa and one follicle; the windows below are chosen to show what
the calls can and cannot say.

Each window is drawn three times: the H&E; the H&E with cell outlines
coloured by call and nuclei in black; and the calls alone. The outlines
are cropped from the same shape elements as above.

``` r

library(patchwork)
he_window <- function(tile, centre, h = 125) {
    img <- jpeg::readJPEG(system.file("extdata", tile,
                                      package = "spatialDataJourneys"))
    cx <- centre[1]; cy <- centre[2]
    ## microns to "global" (image pixels) for crop()
    bb <- st_bbox(c(xmin = cx - h, xmax = cx + h,
                    ymin = cy - h, ymax = cy + h) / 0.2125)
    flip <- function(g) st_set_geometry(g, st_geometry(g) * matrix(c(1, 0, 0, -1), 2))
    w <- flip(st_as_sf(data(crop(cb, bb, j = "global"))))
    n <- flip(st_as_sf(data(crop(nb, bb, j = "global"))))
    i <- match(w$cell_id, colnames(res))
    sc <- res$spot_class[i]
    w$call <- factor(ifelse(is.na(i), "not fitted",
              ifelse(sc %in% c("singlet", "doublet_certain"), res$first_type[i],
              ifelse(sc == "doublet_uncertain", "uncertain", "rejected"))),
              levels = names(pal))
    frame <- list(coord_sf(xlim = c(cx - h, cx + h), ylim = c(-cy - h, -cy + h),
                           expand = FALSE, datum = NA),
                  theme_void())
    he <- annotation_raster(img, xmin = cx - h, xmax = cx + h,
                            ymin = -cy - h, ymax = -cy + h)
    p1 <- ggplot() + he + frame +
        ggtitle(sprintf("H&E, centre (%d, %d) µm", cx, cy))
    p2 <- ggplot() + he +
        geom_sf(data = n, fill = NA, colour = "black", linewidth = 0.15) +
        geom_sf(data = w, aes(colour = call), fill = NA, linewidth = 0.3) +
        scale_colour_manual(values = pal, drop = FALSE, guide = "none") +
        frame + ggtitle("outlines coloured by call")
    p3 <- ggplot() +
        geom_sf(data = w, aes(fill = call), colour = "white", linewidth = 0.1) +
        geom_sf(data = n, fill = NA, colour = "black", linewidth = 0.12) +
        scale_fill_manual(values = pal, drop = FALSE) +
        frame + labs(title = "calls", fill = NULL)
    print(table(w$call))
    p1 + p2 + p3
}
he_window("he_tumour_sheet.jpg", c(9800, 4400))
```

**Carcinoma.** The upper right is moderately differentiated
adenocarcinoma: large cells with vesicular nuclei around glandular
lumens holding debris. The lower left is desmoplastic stroma with an
inflammatory infiltrate. What the calls get right is the large scale:
the tumour is called Epithelium nearly cell for cell, and the stroma
Fibroblast and Myeloid. What they cannot say:

- *Tumour or not.* The reference has no malignant class, so carcinoma is
  “Epithelium”, the same label as the normal villi. Distinguishing them
  takes markers, CEACAM6 among them, not the call.
- *Cell extent.* Tumour cells are much larger than a nucleus plus 5 µm;
  the outlines leave much of their cytoplasm, and its transcripts,
  unassigned.
- *The infiltrate.* The small cells in the stroma, many with dark,
  apparently segmented nuclei, are mostly rejected or not fitted (186 of
  the window’s 650 cells are), and most of the others are called
  Myeloid. They carry few counts, and the reference has no granulocyte
  class to assign them to.

``` r

he_window("he_junction.jpg", c(6750, 2150))
```

**Lymphoid tissue.** In the H&E, almost the whole window is a uniform
sheet of small lymphocytes. The calls divide it into a B-cell follicle
and a T-cell zone with a sharp boundary, which the stain does not show,
and place stroma and a few epithelial cells in the lower right corner.
This is what the transcripts add to the histology. Its cost is visible
too: scattered rejections among the lymphocytes, whose small nuclei and
thin expansions collect too few counts to fit.

## 6. Auditing

Molecule level first, because it can disqualify a gene before any
cell-level conclusion rests on it.

``` r

pq <- panelQC(file.path(xzarr, "points/transcripts/points.parquet"))
S4Vectors::metadata(pq)$control_classes
subset(pq, !is_control & nzchar(flags))
```

Two statistics here earn their place. When the negative control classes
– probe, codeword and unassigned-codeword – agree on per-feature counts,
background is decoding noise spread evenly across codewords rather than
non-specific binding to tissue. And `mean_nd`, the mean distance from a
molecule to the nearest nucleus, separates a gene whose counts land in
the cell that expressed it from one whose counts land in whatever
segmentation mask claimed the territory.

That second statistic has a matching test. Given any cell subset that
looks enriched for something, ask whether its enrichment across all
genes tracks how badly each gene localises:

``` r

## the subset from NOTES-pdac-section.md: CEACAM8+ but CEACAM6- cells
m <- SummarizedExperiment::assay(res, "X")
suspect <- colnames(res)[m["CEACAM8", ] > 0 & m["CEACAM6", ] == 0]
length(suspect)
ag <- ambientGradedEnrichment(res, cells = suspect, localization = pq)
S4Vectors::metadata(ag)$rho
S4Vectors::metadata(ag)$interpretation
```

A strong positive association means the subset consists of masks that
over-capture ambient material, and that its apparent markers are the
panel’s leakiest genes. In the section this package was written from, a
population of 6,361 cells with a coherent three-gene granulocyte
signature, elevated two- to threefold with sequencing depth controlled
exactly, returned rho = 0.57 across 299 genes – the signature was
localisation, not cell identity.

Then cell level.

``` r

cellTypeQC(res, markers = list(B.Cells = "MS4A1", Epithelium = "EPCAM",
                               T.Cells = "CD3E"))
pa <- purificationAudit(res, ref)
S4Vectors::metadata(pa)$retained_in_own_type_bins
S4Vectors::metadata(pa)$destroyed
```

`purificationAudit` separates two outcomes that an overall removal
fraction conflates. Counts removed from cells where a gene does not
belong is purification working; counts removed from cells where it does
belong is a gene being destroyed. Genes divide sharply rather than
continuously between the two, and the destroyed set is worth reading
directly: a gene removed everywhere is one that was never
majority-weight in any cell type, which is the signature of a probe
whose signal does not belong to the cells carrying it.
