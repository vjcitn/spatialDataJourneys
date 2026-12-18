## Export a region for napari_view.py: transcripts with their hover text,
## cell and nucleus outlines, and the cells' calls.
##
##   Rscript export_napari.R cx cy h outdir
##
## cx, cy: centre in microns; h: half-width in microns (150 gives a 300 µm
## square, ~140,000 transcripts and ~2,000 cells). The hover text is
## txwindow.R's, the same as in the Shiny app. Writes into outdir:
##   tx.parquet      x, y, z (µm), gene, cell_id, qv, overlaps_nucleus, role, hover
##   cells.parquet   one row per cell: cell_id, call, hover
##   cells_xy.parquet, nuclei_xy.parquet
##                   outline vertices: shape (row in cells.parquet, or nucleus
##                   number), ring (one per polygon), x, y (µm)
##   meta.json       centre, half-width, palette, legend order

args <- commandArgs(TRUE)
if (length(args) != 4) stop("usage: Rscript export_napari.R cx cy h outdir")
cx <- as.numeric(args[1]); cy <- as.numeric(args[2]); h <- as.numeric(args[3])
outdir <- args[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "txwindow.R"))

ctx <- txContext()
wd <- txWindowData(ctx, cx, cy, h)

## Outer rings only (holes are not drawn), in microns: the shapes'
## intrinsic coordinates are microns; "global" is morphology pixels.
outline <- function(g) {
    co <- st_coordinates(st_geometry(g))
    L <- grep("^L", colnames(co), value = TRUE)
    feat <- co[, L[length(L)]]
    poly <- if (length(L) == 3) co[, "L2"] else 1
    keep <- co[, "L1"] == 1
    out <- data.frame(shape = as.integer(feat), ring = 0L,
                      x = co[, "X"], y = co[, "Y"])[keep, ]
    key <- paste(feat, poly)[keep]
    out$ring <- match(key, unique(key))
    out
}

tx <- wd$tx
arrow::write_parquet(data.frame(x = tx$x, y = tx$y, z = tx$z, gene = tx$feature_name,
                                cell_id = tx$cell_id, qv = tx$qv,
                                overlaps_nucleus = tx$overlaps_nucleus,
                                role = tx$role, hover = tx$hover),
                     file.path(outdir, "tx.parquet"))
arrow::write_parquet(data.frame(cell_id = wd$cells$cell_id,
                                call = as.character(wd$cells$call),
                                hover = wd$cells$hover),
                     file.path(outdir, "cells.parquet"))
arrow::write_parquet(outline(wd$cells), file.path(outdir, "cells_xy.parquet"))
arrow::write_parquet(outline(wd$nuc), file.path(outdir, "nuclei_xy.parquet"))
jsonlite::write_json(list(cx = cx, cy = cy, h = h, palette = as.list(tx_pal),
                          levels = names(tx_pal)),
                     file.path(outdir, "meta.json"), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("wrote %s: %d transcripts, %d cells, %d nuclei\n",
            outdir, nrow(tx), nrow(wd$cells), nrow(wd$nuc)))
print(table(role = tx$role))
