## Shared by txhover.R (command line) and app.R (Shiny): load the xenpanc
## result once, then build, for any small window, a plotly view of the
## transcripts with hover text saying how each enters RCTD's call.
## How to read the hovers: hover-guide.md.
##
## SDJ_SRC, if set, is a spatialDataJourneys checkout to load with pkgload;
## otherwise the installed package is used (needs >= 0.0.4).

suppressMessages({
    src <- Sys.getenv("SDJ_SRC")
    if (nzchar(src)) pkgload::load_all(src, quiet = TRUE) else library(spatialDataJourneys)
    library(SingleCellExperiment); library(spatialdataR); library(sf)
    library(ggplot2); library(plotly); library(dplyr)
})
if (!exists("xenpancResult")) stop("spatialDataJourneys >= 0.0.4 needed; set SDJ_SRC")

tx_pal <- c(B.Cells = "#E69F00", Endothelium = "#56B4E9", Epithelium = "#009E73",
            Fibroblast = "#F0E442", Myeloid = "#0072B2", Plasma = "#D55E00",
            T.Cells = "#CC79A7", uncertain = "#555555", rejected = "#999999",
            `not fitted` = "#DDDDDD")

## One call per cell: confident type, or one of three kinds of no call.
.tx_call <- function(res, i) {
    sc <- res$spot_class[i]
    factor(ifelse(is.na(i), "not fitted",
        ifelse(sc %in% c("singlet", "doublet_certain"), res$first_type[i],
        ifelse(sc == "doublet_uncertain", "uncertain", "rejected"))),
        levels = names(tx_pal))
}

## Everything that does not depend on the window.
txContext <- function() {
    res <- readRDS(xenpancResult())
    xzarr <- xenpancStore()
    rt <- metadata(res)$rctd_tiles
    xy <- reducedDim(res, "spatial")
    list(res = res, xzarr = xzarr,
         cb = readShape(file.path(xzarr, "shapes/cell_boundaries")),
         nb = readShape(file.path(xzarr, "shapes/nucleus_boundaries")),
         tx = arrow::open_dataset(file.path(xzarr, "points/transcripts/points.parquet")),
         ## gene_list_reg: genes in the per-cell fit; renorm: type profiles
         ## after the platform-effect adjustment, as the per-cell fit uses them
         prof = lapply(rt, function(t) as.matrix(t$cell_type_info$renorm[[1]])),
         reg = lapply(rt, `[[`, "gene_list_reg"),
         cells = data.frame(x = xy[, 1], y = xy[, 2],
                            call = .tx_call(res, seq_len(ncol(res)))))
}

.per100 <- function(p) ifelse(p >= 0.01, sprintf("%.2f", 100 * p), sprintf("%.3f", 100 * p))
.floor_p <- 1e-5   # profiles of exactly 0 are compared at this level

## Hover text and role for every transcript, vectorised: a region of a few
## hundred microns holds ~10^5 transcripts.
.tx_explain <- function(ctx, tx, cells) {
    res <- ctx$res
    g <- tx$feature_name
    k <- match(tx$cell_id, cells$cell_id)
    tile <- cells$tile[k]
    a <- cells$first[k]; b <- cells$second[k]
    inreg <- !is.na(tile) & paste(tile, g) %in%
        unlist(lapply(names(ctx$reg), function(t) paste(t, ctx$reg[[t]])))
    role <- ifelse(tx$qv < 20, "below qv 20",
            ifelse(is.na(k), "no cell",
            ifelse(is.na(tile), "cell not fitted",
            ifelse(!g %in% rownames(res), "gene not in reference",
            ifelse(!inreg, "dropped by DE filter", "used")))))

    head <- sprintf("<b>%s</b> transcript, qv %.0f, %s nucleus", g, tx$qv,
                    ifelse(tx$overlaps_nucleus == 1, "over the", "outside the"))
    where <- sprintf("<br>assigned to cell %s, called <b>%s</b>",
                     cells$cell_id[k], as.character(cells$call[k]))
    nreg <- vapply(ctx$reg, length, 0L)[tile]
    hover <- character(length(g))
    w <- role == "below qv 20"
    hover[w] <- paste0(head[w], "<br>qv < 20: below Xenium's quality cutoff; not in the count matrix")
    w <- role == "no cell"
    hover[w] <- paste0(head[w], "<br>assigned to no cell in this window: counts towards no cell")
    w <- role == "cell not fitted"
    hover[w] <- paste0(head[w], where[w], "<br>the cell was not fitted (too few counts): no role in any call")
    w <- role == "gene not in reference"
    hover[w] <- paste0(head[w], where[w], "<br><b>not used</b>: gene is on the panel but not in the reference")
    w <- role == "dropped by DE filter"
    hover[w] <- paste0(head[w], where[w], sprintf(
        "<br><b>not used</b> in the per-cell fit: RCTD's differential-expression<br>filter dropped %s in tile %s (%d of %d shared genes were kept)",
        g[w], tile[w], nreg[w], nrow(res)))

    w <- which(role == "used")
    pa <- pb <- numeric(length(g)); top <- character(length(g))
    for (t in unique(tile[w])) {
        j <- w[tile[w] == t]
        P <- ctx$prof[[t]]
        pa[j] <- P[cbind(g[j], a[j])]; pb[j] <- P[cbind(g[j], b[j])]
        tops <- apply(P, 1, function(p) {
            s <- sort(p, decreasing = TRUE)[1:3]
            paste(sprintf("%s %s", names(s), .per100(s)), collapse = " · ")
        })
        top[j] <- tops[g[j]]
    }
    lr <- log2(pmax(pa, .floor_p) / pmax(pb, .floor_p))
    verdict <- ifelse(abs(lr) < 0.5, sprintf("about neutral between %s and %s", a, b),
               ifelse(lr > 0, sprintf("favours <b>%s</b> over %s", a, b),
                              sprintf("favours <b>%s</b> over %s", b, a)))
    hover[w] <- paste0(head[w], where[w],
        sprintf("<br><b>used</b> in the per-cell fit (tile %s)", tile[w]),
        sprintf("<br>RCTD's first type %s, second type %s; pair weights %.2f, %.2f",
                a[w], b[w], cells$w1[k[w]], cells$w2[k[w]]),
        sprintf("<br>%s expected per 100 counts of a pure cell:", g[w]),
        sprintf("<br>  %s %s vs %s %s", a[w], .per100(pa[w]), b[w], .per100(pb[w])),
        "<br>  highest: ", top[w],
        sprintf("<br>⇒ %s (log2 ratio %+.1f)", verdict[w], lr[w]))
    data.frame(hover = hover, role = role)
}

## The window's data: transcripts, outlines, and every hover text.
txWindowData <- function(ctx, cx, cy, h) {
    res <- ctx$res
    tx <- ctx$tx |>
        filter(x >= cx - h, x < cx + h, y >= cy - h, y < cy + h) |>
        select(x, y, z, feature_name, cell_id, overlaps_nucleus, qv) |>
        collect()
    tx$feature_name <- as.character(tx$feature_name)
    tx <- tx[!grepl("Codeword", tx$feature_name), ]

    bb <- st_bbox(c(xmin = cx - h, xmax = cx + h, ymin = cy - h, ymax = cy + h) / 0.2125)
    cells <- st_as_sf(data(crop(ctx$cb, bb, j = "global")))
    nuc <- st_as_sf(data(crop(ctx$nb, bb, j = "global")))

    i <- match(cells$cell_id, colnames(res))
    sc <- res$spot_class[i]
    cells$call <- .tx_call(res, i)
    wu <- res$rctd_weights_unconfident
    pw <- function(type) wu[cbind(i, match(type, colnames(wu)))]
    cells$first <- res$first_type[i]; cells$second <- res$second_type[i]
    cells$tile <- res$tile[i]
    cells$w1 <- pw(cells$first); cells$w2 <- pw(cells$second)
    cells$hover <- ifelse(is.na(i),
        sprintf("<b>cell %s</b><br>not fitted: too few counts for RCTD", cells$cell_id),
        sprintf("<b>cell %s</b>: %s<br>RCTD class %s<br>first type %s, second type %s<br>pair weights %s %.2f + %s %.2f",
                cells$cell_id, cells$call, sc, cells$first, cells$second,
                cells$first, cells$w1, cells$second, cells$w2))

    tx[c("hover", "role")] <- .tx_explain(ctx, tx, cells)
    list(cx = cx, cy = cy, h = h, tx = tx, cells = cells, nuc = nuc)
}

## The plotly view of txWindowData().
txWindowPlot <- function(wd) {
    cx <- wd$cx; cy <- wd$cy; h <- wd$h
    flip <- function(g) st_set_geometry(g, st_geometry(g) * matrix(c(1, 0, 0, -1), 2))
    cells <- flip(wd$cells); nuc <- flip(wd$nuc)
    p <- suppressWarnings(ggplot() +
        geom_sf(data = cells, aes(fill = call, text = hover), colour = "grey35",
                linewidth = 0.25, alpha = 0.35) +
        geom_sf(data = nuc, fill = NA, colour = "grey25", linewidth = 0.2) +
        geom_point(data = wd$tx, aes(x, -y, text = hover), size = 0.5, colour = "black") +
        scale_fill_manual(values = tx_pal, drop = TRUE) +
        scale_y_continuous(labels = function(b) -b) +
        coord_sf(xlim = c(cx - h, cx + h), ylim = c(-cy - h, -cy + h), expand = FALSE) +
        labs(fill = NULL, x = "x (µm)", y = "y (µm)") +
        theme_minimal())
    suppressWarnings(ggplotly(p, tooltip = "text")) |>
        layout(hoverlabel = list(align = "left", bgcolor = "white", font = list(size = 12)),
               title = list(text = sprintf(
                   paste0("Transcripts in a %g µm window at (%g, %g) µm: hover a dot for its role in the call",
                          "<br><sup>Profiles are RCTD's, after its platform-effect adjustment, for the cell's tile. ",
                          "The log2 ratio is one transcript's evidence under a Poisson model; ",
                          "RCTD's lognormal noise term (sigma) makes the real contribution smaller.</sup>"),
                   2 * h, cx, cy), font = list(size = 14)), margin = list(t = 80)) |>
        toWebGL()
}
