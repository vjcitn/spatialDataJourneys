## Builds inst/extdata/toy/toy_fit.rds, the small fitted section used by
## the examples of cellTypeQC() and purificationAudit(), which need
## rctdSplitTiled() output and would otherwise each spend ~20 s fitting.
##
## Usage (from the package root, with the package installed or loadable):
##   Rscript inst/scripts/make-toy-fit.R OUTDIR
##
## The data are simulated: 3 cell types (A, B, C), each with 20 marker
## genes expressed at Poisson rate 8 against a background rate of 0.5, over
## 60 genes. The reference has 40 cells per type; the section has 300
## cells with types drawn uniformly at random and uniform coordinates on a
## 100 x 100 square. RCTD (doublet mode) and SPLIT run with the package
## defaults apart from ref_UMI_min = 0 and max_cores = 1, on one tile.
##
## RCTD draws cells at random to choose sigma, so the seed below is set
## before the fit, as the package documents, not inside it.

args <- commandArgs(TRUE)
if (length(args) != 1L) stop("usage: Rscript make-toy-fit.R OUTDIR")
out <- args[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

if (requireNamespace("devtools", quietly = TRUE) && file.exists("DESCRIPTION")) {
    devtools::load_all(".", quiet = TRUE)
} else {
    library(spatialDataJourneys)
}

set.seed(20261225)
ng <- 60L
types <- c("A", "B", "C")
prof <- matrix(0.5, ng, 3L, dimnames = list(paste0("g", seq_len(ng)), types))
for (k in seq_along(types)) prof[(k - 1L) * 20L + seq_len(20L), k] <- 8

lab <- rep(types, each = 40L)
rc <- matrix(stats::rpois(ng * length(lab), prof[, lab]), ng,
             dimnames = list(rownames(prof), paste0("r", seq_along(lab))))
reference <- cellTypeReference(rc, lab, source = "simulated toy reference")

ncell <- 300L
truth <- sample(types, ncell, replace = TRUE)
names(truth) <- paste0("c", seq_len(ncell))
xc <- matrix(stats::rpois(ng * ncell, prof[, truth]), ng,
             dimnames = list(rownames(prof), names(truth)))
xy <- cbind(x = stats::runif(ncell, 0, 100), y = stats::runif(ncell, 0, 100))
x <- SingleCellExperiment::SingleCellExperiment(
    list(counts = xc), reducedDims = list(spatial = xy))

cache <- tileCache(file.path(tempdir(), "toy_cache"))
section <- rctdSplitTiled(x, reference, tiles = tileGrid(1L, 1L),
                          rctd = rctdParams(ref_UMI_min = 0, max_cores = 1L),
                          cache = cache)
section$truth <- unname(truth[colnames(section)])

f <- file.path(out, "toy_fit.rds")
saveRDS(list(section = section, reference = reference), f, compress = "xz")
cat("wrote", f, format(file.size(f), big.mark = ","), "bytes\n")
print(table(truth = section$truth, first_type = section$first_type))
