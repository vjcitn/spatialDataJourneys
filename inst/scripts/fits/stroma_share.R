## Does HER2+ Rep2's larger stromal share (against Rep1) come from the
## tissue in the section, or from the fits calling the same tissue
## differently? Reads the three Rep1 and three Rep2 RCTD results; fits
## nothing. Figures for the 2027-01-01 results are in README.md here.
##
##   SDJ_REP1_DIR=<dir> Rscript stroma_share.R [window_um]
##
## Environment (no default; the script stops if it is unset):
##   SDJ_REP1_DIR  directory holding Rep1's results from run_rctd.R:
##                 result_flex.rds, result_wu.rds, result_wu_minor.rds
## Rep2's results come from fitResult("her2posRep2", <reference>) (52-67 MB
## each from OSN on first use, MD5 checked).
##
## Method. The field is cut into square windows of window_um microns
## (default 100; coordinates are reducedDim "spatial", in microns). Each
## window gets an epithelial fraction e = epi / (epi + fib) from raw counts
## (assay "X"), summed over its cells, of two marker sets:
##   epi: EPCAM KRT7 KRT8 ERBB2 CDH1 ELF3 CLDN4
##   fib: LUM POSTN PDGFRA SFRP4 FBLN1 MMP2 CCDC80 MEDAG
## e uses no RCTD output, so it describes the tissue independently of the
## fits. Windows with fewer than 20 marker counts form a class of their own.
## Cells are classed by their window's e (breaks 0, .1, .3, .5, .7, .9, 1).
## With w_k the share of fitted cells in class k and s_k the share of them
## whose first_type is the reference's stromal type, the stromal share is
## S = sum_k w_k s_k, and the Rep1 -> Rep2 difference splits exactly as
##   composition  sum_k (w2_k - w1_k) (s1_k + s2_k) / 2
##   within-class sum_k (s2_k - s1_k) (w1_k + w2_k) / 2.
## Then the field is cut into thirds along y (image y grows downward, so
## "bottom" is the lower part in napari) to see where Rep2's stroma lies.
## The sections are not registered to each other: thirds are positions in
## the field, not matched anatomy. The decomposition needs no alignment.
##
## Deterministic; no random numbers are drawn.

need <- function(v) {
    x <- Sys.getenv(v)
    if (!nzchar(x)) stop(v, " is not set")
    x
}
options(error = function() quit(save = "no", status = 1L), width = 120)
suppressPackageStartupMessages({
    library(spatialDataJourneys); library(SingleCellExperiment); library(Matrix)
})
if (packageVersion("spatialDataJourneys") < "0.0.35")
    stop("needs spatialDataJourneys >= 0.0.35 (fitResult())")

rep1_dir <- need("SDJ_REP1_DIR")
args <- commandArgs(TRUE)
W <- if (length(args)) as.numeric(args[1]) else 100
if (is.na(W) || W <= 0) stop("window_um must be a positive number")

EPI <- c("EPCAM", "KRT7", "KRT8", "ERBB2", "CDH1", "ELF3", "CLDN4")
FIB <- c("LUM", "POSTN", "PDGFRA", "SFRP4", "FBLN1", "MMP2", "CCDC80", "MEDAG")
MINMARK <- 20
BRK <- c(0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0001)
CLS <- c(sprintf("e %.1f-%.1f", BRK[-7], pmin(BRK[-1], 1)), "few markers")
STROMA <- c(flex = "Stromal", wu = "CAFs", wu_minor = "CAFs MSC iCAF-like")

## window of each cell, and that window's e, via a sparse cell x window
## indicator (no per-gene row extraction)
windowE <- function(x) {
    m <- reducedDim(x, "spatial")
    win <- paste(floor(m[, 1] / W), floor(m[, 2] / W))
    u <- unique(win); j <- match(win, u)
    ind <- sparseMatrix(i = seq_along(win), j = j, x = 1, dims = c(length(win), length(u)))
    X <- assay(x, "X")
    epi <- colSums(as.matrix(X[EPI, ] %*% ind))
    fib <- colSums(as.matrix(X[FIB, ] %*% ind))
    e <- epi / (epi + fib)
    k <- ifelse(epi + fib < MINMARK, length(CLS), findInterval(e, BRK))
    data.frame(e = e[j], cls = factor(CLS[k[j]], CLS), x = m[, 1], y = m[, 2],
               n_win = tabulate(j)[j], win = j)
}

d <- vector("list", length(STROMA)); names(d) <- names(STROMA)
for (r in names(STROMA)) {
    f1 <- file.path(rep1_dir, sprintf("result_%s.rds", r))
    if (!file.exists(f1)) stop("not found: ", f1)
    x <- list(Rep1 = readRDS(f1), Rep2 = readRDS(fitResult("her2posRep2", r)))
    d[[r]] <- lapply(x, function(s) {
        z <- windowE(s); z$first_type <- as.character(s$first_type); z })
}

cat(sprintf("Windows of %g um\n", W))
for (s in c("Rep1", "Rep2")) {
    z <- d$flex[[s]]; zw <- z[!duplicated(z$win), ]
    cat(sprintf("  %s: %d fitted cells in %d windows; median %d cells per window\n",
                s, nrow(z), nrow(zw), as.integer(median(zw$n_win))))
}

for (r in names(STROMA)) {
    st <- lapply(d[[r]], function(z) z$first_type == STROMA[[r]])
    S <- vapply(st, mean, 0)
    w <- sapply(d[[r]], function(z) prop.table(table(z$cls)))
    s <- mapply(function(z, a) tapply(a, z$cls, mean), d[[r]], st)
    s[is.na(s)] <- 0
    comp <- sum((w[, 2] - w[, 1]) * (s[, 1] + s[, 2]) / 2)
    within <- sum((s[, 2] - s[, 1]) * (w[, 1] + w[, 2]) / 2)
    cat(sprintf("\n== %s (%s)\nstromal share %.1f%% -> %.1f%%: %+.1f pp = composition %+.1f + within-class %+.1f\n",
                r, STROMA[[r]], 100 * S[1], 100 * S[2], 100 * diff(S), 100 * comp, 100 * within))
    print(data.frame(class = CLS,
                     pct_cells_Rep1 = round(100 * w[, 1], 1), pct_cells_Rep2 = round(100 * w[, 2], 1),
                     pct_stromal_Rep1 = round(100 * s[, 1], 1), pct_stromal_Rep2 = round(100 * s[, 2], 1)),
          row.names = FALSE)
}

## Wu minor splits CAFs in two; summed, they compare with the other references
cat("\nWu minor, both CAF types (iCAF-like + myCAF-like):\n")
for (s in c("Rep1", "Rep2")) {
    ft <- d$wu_minor[[s]]$first_type
    cat(sprintf("  %s: %.1f%% (iCAF-like %.1f, myCAF-like %.1f)\n", s,
                100 * mean(grepl("^CAFs", ft)), 100 * mean(ft == "CAFs MSC iCAF-like"),
                100 * mean(ft == "CAFs myCAF-like")))
}

## thirds of the common field along y, Flex calls
ymax <- max(vapply(d$flex, function(z) max(z$y), 0))
xmax <- max(vapply(d$flex, function(z) max(z$x), 0))
third_mm2 <- (xmax / 1000) * (ymax / 3000)
cat(sprintf("\nThirds of the %.0f x %.0f um field along y (Flex; cells per mm2 of field, not of tissue):\n",
            xmax, ymax))
for (s in c("Rep1", "Rep2")) {
    z <- d$flex[[s]]
    th <- cut(z$y, ymax * (0:3) / 3, c("top", "middle", "bottom"), include.lowest = TRUE)
    st <- z$first_type == STROMA[["flex"]]
    n <- as.vector(table(th))
    print(data.frame(section = s, third = levels(th), cells = n,
                     cells_per_mm2 = round(n / third_mm2),
                     pct_e_below_0.1 = round(100 * as.vector(tapply(z$e < 0.1 & z$cls != "few markers", th, mean)), 1),
                     pct_stromal = round(100 * as.vector(tapply(st, th, mean)), 1),
                     stromal_cells = as.vector(tapply(st, th, sum))),
          row.names = FALSE)
    if (s == "Rep2") {
        keep <- th != "bottom"
        cat(sprintf("Rep2 without its bottom third: stromal share %.1f%% (%d of %d stromal calls are in the bottom third)\n",
                    100 * mean(st[keep]), sum(st[!keep]), sum(st)))
    }
}
