## Time one tile of a section at several worker counts with rctdTiming().
##
##   SDJ_STORE=<SpatialData .zarr>  SDJ_REF=<reference .rds>  \
##   Rscript time-tile.R <outdir> [cores ...]      # default cores: 1 2 4
##
## Optional: SDJ_N_CELLS (default 10000), SDJ_REF_UMI_MIN (default 25),
## SDJ_SEED (default 20261228). Writes <outdir>/timing.csv, one row per
## setting, <outdir>/memory.csv, the memory samples, and keeps each
## setting's log in <outdir>/c<k>/run.log. Needs the installed
## spatialDataJourneys, spatialdataR, spacexr (Bioconductor fork), SPLIT,
## callr and ps.
need <- function(v) {
    x <- Sys.getenv(v)
    if (!nzchar(x)) stop("environment variable ", v, " is not set", call. = FALSE)
    x
}
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript time-tile.R <outdir> [cores ...]")
out <- args[1]
cores <- if (length(args) > 1) as.integer(args[-1]) else c(1L, 2L, 4L)
num <- function(v, d) as.numeric(Sys.getenv(v, d))

suppressPackageStartupMessages({
    library(spatialDataJourneys)
    library(spatialdataR)
})
x <- table(readSpatialData(need("SDJ_STORE")))
ref <- readRDS(need("SDJ_REF"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

set.seed(num("SDJ_SEED", "20261228"))
tm <- rctdTiming(x, ref, cores = cores, n_cells = num("SDJ_N_CELLS", "10000"),
                 rctd = rctdParams(ref_UMI_min = num("SDJ_REF_UMI_MIN", "25")),
                 dir = out)
sys <- attr(tm, "system")
tm$os <- sys$os; tm$cpus <- sys$cpus; tm$memory_mb <- sys$memory_mb
print(tm)
utils::write.csv(tm, file.path(out, "timing.csv"), row.names = FALSE)
mem <- attr(tm, "memory")
mem <- do.call(rbind, lapply(names(mem), function(k)
    data.frame(setting = k, mem[[k]])))
utils::write.csv(mem, file.path(out, "memory.csv"), row.names = FALSE)
