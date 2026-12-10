## ---------------------------------------------------------------------
## Figures for pancJourney1.md
##
## Every value plotted here is a statistic computed in the original
## analysis session and is reproduced verbatim in the DATA section below.
## Nothing is simulated, smoothed or interpolated: where a figure would
## need per-observation data that is not retained (the 299-gene
## enrichment-vs-localisation scatter behind rho = 0.565), no figure is
## drawn and the statistic is reported in the text instead.
##
## SVG is emitted directly so the figures regenerate with base R alone.
##   Rscript make-figures.R
## ---------------------------------------------------------------------

OUT <- "figures"; dir.create(OUT, showWarnings = FALSE)

## -- palette (validated: adjacent CVD dE 26.6, all-pairs 3-slot 12.6) --
BLUE <- "#257de0"; ORANGE <- "#f47230"; AQUA <- "#00b894"
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e6e6e6"; SURF <- "#ffffff"
FONT <- "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"

## -- minimal SVG emitter -----------------------------------------------
new_svg <- function(w, h) {
  e <- new.env(parent = emptyenv()); e$w <- w; e$h <- h
  e$n <- 0L; e$buf <- character(256)
  e
}
emit <- function(s, x) {
  s$n <- s$n + 1L
  if (s$n > length(s$buf)) length(s$buf) <- 2L * length(s$buf)
  s$buf[s$n] <- x
  invisible(s)
}
esc <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
svg_rect <- function(s, x, y, w, h, fill, rx = 0)
  emit(s, sprintf('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" rx="%.1f" fill="%s"/>',
                  x, y, max(w, 0), max(h, 0), rx, fill))
svg_line <- function(s, x1, y1, x2, y2, col = GRID, w = 1, dash = NULL)
  emit(s, sprintf('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.1f"%s/>',
                  x1, y1, x2, y2, col, w,
                  if (is.null(dash)) "" else sprintf(' stroke-dasharray="%s"', dash)))
svg_txt <- function(s, x, y, t, size = 11, col = INK, anchor = "start",
                    weight = "normal")
  emit(s, sprintf('<text x="%.2f" y="%.2f" font-family="%s" font-size="%.1f" fill="%s" text-anchor="%s" font-weight="%s">%s</text>',
                  x, y, FONT, size, col, anchor, weight, esc(t)))
svg_circ <- function(s, x, y, r, fill, stroke = SURF, sw = 2)
  emit(s, sprintf('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="%s" stroke-width="%.1f"/>',
                  x, y, r, fill, stroke, sw))
write_svg <- function(s, file) {
  hdr <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">',
                 s$w, s$h, s$w, s$h)
  bg <- sprintf('<rect width="%d" height="%d" fill="%s"/>', s$w, s$h, SURF)
  writeLines(c(hdr, bg, s$buf[seq_len(s$n)], "</svg>"), file.path(OUT, file))
  cat("wrote", file.path(OUT, file), "\n")
}
## title + optional caveat, returns y of first plot row
head_block <- function(s, title, caveat = NULL) {
  svg_txt(s, 14, 22, title, size = 13, weight = "600")
  if (!is.null(caveat)) svg_txt(s, 14, 39, caveat, size = 10.5, col = INK2)
  if (is.null(caveat)) 38 else 55
}
legend_row <- function(s, y, labs, cols) {
  x <- 14
  for (i in seq_along(labs)) {
    svg_rect(s, x, y - 8, 10, 10, cols[i], rx = 2)
    svg_txt(s, x + 15, y, labs[i], size = 10.5, col = INK2)
    x <- x + 20 + 7.0 * nchar(labs[i])
  }
}

## =====================================================================
## DATA  (all from the original session; see pancJourney1.md Methods)
## =====================================================================
comp_type <- c(Epithelium = 89322, Fibroblast = 55581, Myeloid = 29023,
               T.Cells = 14899, Plasma = 10600, B.Cells = 10210,
               Endothelium = 7609)
grad <- list(labels = c("B + Plasma + T cells", "Epithelium"),
             left = c(30.8, 24.7), right = c(11.6, 46.6))
pos <- data.frame(
  feature = c("CD3E", "PTPRC", "EPCAM", "S100A9", "G0S2", "CEACAM6", "CEACAM8"),
  n       = c(11125, 20060, 742568, 113723, 74164, 819633, 205898),
  in_nuc  = c(0.469, 0.455, 0.339, 0.269, 0.270, 0.302, 0.311),
  mean_nd = c(2.29, 2.25, 2.16, 2.99, 3.17, 2.67, 2.38),
  stringsAsFactors = FALSE)
pcor <- c("CEACAM8 ~ CEACAM6" = 0.652, "CEACAM1 ~ CEACAM6" = 0.579,
          "EPCAM ~ CEACAM6" = 0.246, "CEACAM8 ~ EPCAM" = 0.199)
pcor_is_test <- c(TRUE, FALSE, FALSE, TRUE)
strat_genes <- c("S100A9", "G0S2", "CXCR2", "EPCAM")
strat <- rbind(
  Epithelium = c(7.52, 10.74, 2.20, 49.57) / c(2.49, 2.70, 0.73, 76.68),
  Myeloid    = c(38.46, 37.34, 3.85, 5.96) / c(30.84, 22.71, 3.58, 9.54),
  Fibroblast = c(4.92, 1.80, 1.56, 8.95) / c(4.66, 1.19, 1.36, 10.36))
colnames(strat) <- strat_genes
cdist <- c(`1` = 5704, `2` = 581, `3` = 63, `4` = 12, `5` = 1)

## =====================================================================
## Fig 1 - composition of the fitted section
## =====================================================================
{
  W <- 700; rowh <- 26; s <- new_svg(W, 38 + length(comp_type) * rowh + 22)
  y <- head_block(s, "Cell type composition, 217,244 fitted cells")
  lab_w <- 92; x0 <- 14 + lab_w + 10; barmax <- W - x0 - 118
  mx <- max(comp_type)
  for (i in seq_along(comp_type)) {
    yy <- y + (i - 1) * rowh
    svg_txt(s, 14 + lab_w, yy + 11, names(comp_type)[i], size = 11, anchor = "end")
    bw <- barmax * comp_type[i] / mx
    svg_rect(s, x0, yy + 2, bw, 15, BLUE, rx = 4)
    svg_txt(s, x0 + bw + 8, yy + 14,
            sprintf("%s  (%.1f%%)", format(comp_type[i], big.mark = ","),
                    100 * comp_type[i] / sum(comp_type)), size = 10.5, col = INK2)
  }
  write_svg(s, "fig1-composition.svg")
}

## =====================================================================
## Fig 2 - the composition gradient across the section
## =====================================================================
{
  W <- 560; s <- new_svg(W, 196)
  y <- head_block(s, "Composition either side of x = 5000 um",
                  "Percentage of fitted cells in each half of the section")
  legend_row(s, y + 6, c("Left half (x < 5000)", "Right half (x > 5000)"),
             c(BLUE, ORANGE))
  y <- y + 24
  plot_w <- W - 190; x0 <- 176
  mx <- 50
  for (i in seq_along(grad$labels)) {
    yy <- y + (i - 1) * 56
    svg_txt(s, 164, yy + 20, grad$labels[i], size = 11, anchor = "end")
    for (j in 1:2) {
      v <- if (j == 1) grad$left[i] else grad$right[i]
      by <- yy + (j - 1) * 20
      bw <- plot_w * v / mx
      svg_rect(s, x0, by, bw, 16, if (j == 1) BLUE else ORANGE, rx = 4)
      svg_txt(s, x0 + bw + 8, by + 12.5, sprintf("%.1f%%", v),
              size = 10.5, col = INK2)
    }
  }
  write_svg(s, "fig2-composition-gradient.svg")
}

## =====================================================================
## Fig 3 - molecular positioning: where each gene's molecules sit
## =====================================================================
{
  W <- 620; H <- 400; s <- new_svg(W, H)
  y0 <- head_block(s, "Molecule position relative to the nearest nucleus",
                   "Q20 molecules. CEACAM8 sits with the epithelial genes, not the diffuse ones.")
  L <- 66; R <- W - 150; T <- y0 + 8; B <- H - 52
  xr <- c(0.25, 0.49); yr <- c(2.0, 3.3)
  sx <- function(v) L + (v - xr[1]) / diff(xr) * (R - L)
  sy <- function(v) B - (v - yr[1]) / diff(yr) * (B - T)
  for (g in seq(2.0, 3.2, by = 0.4)) {
    svg_line(s, L, sy(g), R, sy(g), GRID, 1)
    svg_txt(s, L - 8, sy(g) + 4, sprintf("%.1f", g), size = 10, col = INK2,
            anchor = "end")
  }
  for (g in seq(0.25, 0.45, by = 0.05)) {
    svg_line(s, sx(g), B, sx(g), T, GRID, 1)
    svg_txt(s, sx(g), B + 18, sprintf("%.2f", g), size = 10, col = INK2,
            anchor = "middle")
  }
  svg_line(s, L, B, R, B, "#cccccc", 1.5)
  svg_txt(s, (L + R) / 2, B + 38, "fraction of molecules inside a nucleus",
          size = 11, col = INK2, anchor = "middle")
  emit(s, sprintf('<text transform="translate(18,%.1f) rotate(-90)" font-family="%s" font-size="11" fill="%s" text-anchor="middle">mean distance to nearest nucleus (um)</text>',
                  (T + B) / 2, FONT, INK2))
  ## label offsets chosen to avoid collisions
  off <- list(CD3E = c(12, -4), PTPRC = c(12, 12), EPCAM = c(12, 4),
              S100A9 = c(12, 4), G0S2 = c(12, 4), CEACAM6 = c(12, 4),
              CEACAM8 = c(13, 4))
  for (i in seq_len(nrow(pos))) {
    hot <- pos$feature[i] == "CEACAM8"
    r <- 5 + 4 * sqrt(pos$n[i] / max(pos$n))
    svg_circ(s, sx(pos$in_nuc[i]), sy(pos$mean_nd[i]), r,
             if (hot) ORANGE else BLUE)
    o <- off[[pos$feature[i]]]
    svg_txt(s, sx(pos$in_nuc[i]) + r + o[1] - 6,
            sy(pos$mean_nd[i]) + o[2], pos$feature[i], size = 11,
            col = if (hot) ORANGE else INK,
            weight = if (hot) "600" else "normal")
  }
  svg_txt(s, W - 136, T + 12, "marker area is", size = 10, col = INK2)
  svg_txt(s, W - 136, T + 26, "molecule count", size = 10, col = INK2)
  write_svg(s, "fig3-molecule-positioning.svg")
}

## =====================================================================
## Fig 4 - depth-controlled partial correlations within epithelium
## =====================================================================
{
  W <- 620; rowh <- 30; s <- new_svg(W, 56 + length(pcor) * rowh + 30)
  y <- head_block(s, "Partial correlation within epithelium, total counts held fixed",
                  "Spearman on log1p counts. Lower two pairs are co-expression controls.")
  legend_row(s, y + 6, c("CEACAM8 pair", "control pair"), c(ORANGE, BLUE))
  y <- y + 22
  lab_w <- 150; x0 <- 14 + lab_w + 10; barmax <- W - x0 - 60
  for (i in seq_along(pcor)) {
    yy <- y + (i - 1) * rowh
    svg_txt(s, 14 + lab_w, yy + 13, names(pcor)[i], size = 11, anchor = "end")
    bw <- barmax * pcor[i] / 0.70
    svg_rect(s, x0, yy + 2, bw, 16, if (pcor_is_test[i]) ORANGE else BLUE, rx = 4)
    svg_txt(s, x0 + bw + 8, yy + 15, sprintf("%.3f", pcor[i]), size = 10.5,
            col = INK2)
  }
  write_svg(s, "fig4-partial-correlations.svg")
}

## =====================================================================
## Fig 5 - the apparent granulocyte module, stratified by called type
## =====================================================================
{
  W <- 640; s <- new_svg(W, 288)
  y <- head_block(s, "Enrichment in CEACAM8+/CEACAM6- cells, by called cell type",
                  "Counts per 1000 total counts, residual cells over other right-half cells of the same type")
  legend_row(s, y + 6, rownames(strat), c(BLUE, ORANGE, AQUA))
  y <- y + 20
  L <- 46; R <- W - 24; T <- y; B <- 232
  mx <- 4.2
  sy <- function(v) B - v / mx * (B - T)
  for (g in c(1, 2, 3, 4)) {
    svg_line(s, L, sy(g), R, sy(g), if (g == 1) "#bbbbbb" else GRID,
             if (g == 1) 1.5 else 1, if (g == 1) "4 3" else NULL)
    svg_txt(s, L - 8, sy(g) + 4, sprintf("%dx", g), size = 10, col = INK2,
            anchor = "end")
  }
  svg_line(s, L, B, R, B, "#cccccc", 1.5)
  grpw <- (R - L) / length(strat_genes)
  bw <- 20
  for (j in seq_along(strat_genes)) {
    cx <- L + (j - 0.5) * grpw
    svg_txt(s, cx, B + 18, strat_genes[j], size = 11, anchor = "middle")
    for (i in 1:3) {
      v <- strat[i, j]
      bx <- cx - 1.5 * (bw + 2) + (i - 1) * (bw + 2)
      svg_rect(s, bx, sy(v), bw, B - sy(v), c(BLUE, ORANGE, AQUA)[i], rx = 4)
      svg_txt(s, bx + bw / 2, sy(v) - 5, sprintf("%.2f", v), size = 9,
              col = INK2, anchor = "middle")
    }
  }
  svg_txt(s, L, B + 38,
          "1x = no difference. EPCAM is the control: diluted in every compartment.",
          size = 10, col = INK2)
  write_svg(s, "fig5-granulocyte-module.svg")
}

## =====================================================================
## Fig 6 - CEACAM8 count distribution in the residual cells
## =====================================================================
{
  W <- 460; s <- new_svg(W, 272)
  y <- head_block(s, "CEACAM8 counts per cell in the 6,361 CEACAM6-negative cells",
                  "Sparse single counts: consistent with cross-hybridisation or with RNA-poor cells")
  L <- 56; R <- W - 24; T <- y + 6; B <- 212
  mx <- 6000
  for (g in seq(0, 6000, by = 2000)) {
    svg_line(s, L, B - g / mx * (B - T), R, B - g / mx * (B - T), GRID, 1)
    svg_txt(s, L - 8, B - g / mx * (B - T) + 4, format(g, big.mark = ","),
            size = 10, col = INK2, anchor = "end")
  }
  svg_line(s, L, B, R, B, "#cccccc", 1.5)
  grpw <- (R - L) / length(cdist); bw <- min(34, grpw - 10)
  for (i in seq_along(cdist)) {
    cx <- L + (i - 0.5) * grpw
    h <- cdist[i] / mx * (B - T)
    svg_rect(s, cx - bw / 2, B - h, bw, h, BLUE, rx = 4)
    svg_txt(s, cx, B - h - 6, format(cdist[i], big.mark = ","), size = 9.5,
            col = INK2, anchor = "middle")
    svg_txt(s, cx, B + 18, names(cdist)[i], size = 11, anchor = "middle")
  }
  svg_txt(s, (L + R) / 2, B + 38, "CEACAM8 counts in the cell", size = 11,
          col = INK2, anchor = "middle")
  write_svg(s, "fig6-count-distribution.svg")
}
cat("\nall figures written\n")
