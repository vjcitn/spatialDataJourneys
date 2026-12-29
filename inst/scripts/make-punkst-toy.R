## Builds inst/extdata/toy/punkst_toy/, the simulated section used by the
## examples and tests of punkstFit(). It is laid out as a SpatialData store
## is, as far as punkstFit() reads one:
##   points/transcripts/points.parquet/part.0.parquet   the transcripts
##   section.rds                                        table(sd) stand-in
##
## Usage (from the package root):
##   Rscript inst/scripts/make-punkst-toy.R inst/extdata/toy/punkst_toy
##
## The data are simulated. 3 cell types (A, B, C) have disjoint 20-gene
## marker blocks over 60 genes (rate 8 against background 0.5, as in
## make-toy-fit.R). Cells sit on a jittered 10 um grid over 300 x 300 um.
## A cell's type is that of its vertical band (domain: x < 100 A, < 200 B,
## else C), except for 15% of cells whose type is drawn at random, so that
## a per-cell call can be told from a per-domain one. Each cell emits
## Poisson(60) transcripts scattered N(0, 3 um) around its centre, with
## Xenium's columns; 10% more transcripts are unassigned background
## ("UNASSIGNED"), uniform over the square, genes uniform. The section's
## counts are the assigned transcripts, in assay "X" as a store's table
## has them, with coordinates in reducedDim "spatial" (microns).

args <- commandArgs(TRUE)
if (length(args) != 1L) stop("usage: Rscript make-punkst-toy.R OUTDIR")
out <- args[1]
options(error = function() quit(status = 1))

set.seed(20261229)
ng <- 60L
types <- c("A", "B", "C")
genes <- paste0("g", seq_len(ng))
prof <- matrix(0.5, ng, 3L, dimnames = list(genes, types))
for (k in 1:3) prof[(k - 1L) * 20L + 1:20, k] <- 8
prof <- sweep(prof, 2, colSums(prof), "/")

g <- expand.grid(i = 0:29, j = 0:29)
nc <- nrow(g)
cx <- g$i * 10 + 5 + stats::runif(nc, -2, 2)
cy <- g$j * 10 + 5 + stats::runif(nc, -2, 2)
domain <- types[findInterval(cx, c(0, 100, 200))]
truth <- ifelse(stats::runif(nc) < 0.15, sample(types, nc, TRUE), domain)
cid <- sprintf("cell%03d", seq_len(nc))

n <- stats::rpois(nc, 60)
own <- rep(seq_len(nc), n)
gene <- integer(length(own))
for (k in 1:3) {
    w <- truth[own] == types[k]
    gene[w] <- sample.int(ng, sum(w), TRUE, prof[, k])
}
nb <- round(0.1 * length(own))
tx <- data.frame(
    x = c(cx[own] + stats::rnorm(length(own), 0, 3), stats::runif(nb, 0, 300)),
    y = c(cy[own] + stats::rnorm(length(own), 0, 3), stats::runif(nb, 0, 300)),
    feature_name = factor(c(genes[gene], sample(genes, nb, TRUE)), levels = genes),
    cell_id = c(cid[own], rep("UNASSIGNED", nb)),
    overlaps_nucleus = c(as.integer(stats::runif(length(own)) < 0.5),
                         integer(nb)),
    qv = 40)
## round to 0.01 um, keeping the parquet small
tx$x <- round(tx$x, 2); tx$y <- round(tx$y, 2)

counts <- Matrix::sparseMatrix(i = gene, j = own, x = 1, dims = c(ng, nc),
                               dimnames = list(genes, cid))
section <- SingleCellExperiment::SingleCellExperiment(
    list(X = counts),
    reducedDims = list(spatial = cbind(x = cx, y = cy)))
section$truth <- truth
section$domain <- domain

pq <- file.path(out, "points", "transcripts", "points.parquet")
dir.create(pq, recursive = TRUE, showWarnings = FALSE)
## float32 coordinates and qv, as Xenium writes them; zstd keeps it small
tb <- arrow::arrow_table(tx, schema = arrow::schema(
    x = arrow::float32(), y = arrow::float32(),
    feature_name = arrow::dictionary(arrow::int16(), arrow::utf8()),
    cell_id = arrow::utf8(), overlaps_nucleus = arrow::uint8(),
    qv = arrow::float32()))
arrow::write_parquet(tb, file.path(pq, "part.0.parquet"),
                     compression = "zstd", compression_level = 19L)
saveRDS(section, file.path(out, "section.rds"), compress = "xz")
cat(nc, "cells,", nrow(tx), "transcripts,", nb, "unassigned\n")
print(table(truth = truth, domain = domain))
for (f in list.files(out, recursive = TRUE, full.names = TRUE))
    cat(sprintf("%-60s %9s bytes\n", f, format(file.size(f), big.mark = ",")))
