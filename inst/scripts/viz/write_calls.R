## Write RCTD calls into a copy of the store's table with spatialdataR's
## writeTable() (devel, from HelenaLC/spatialdataR PR #301; needs
## Rarr >= 2.3.11). Workarounds below are for HelenaLC/spatialdataR#312.
##
##   cp -cR "$(Rscript -e 'cat(spatialDataJourneys::xenpancStore())')" XZARR_calls
##   Rscript write_calls.R XZARR_calls
##
## or, for another section, with the rctdSplitTiled() result fitted to it:
##
##   cp -cR section.zarr section_calls.zarr
##   Rscript write_calls.R section_calls.zarr result.rds
##
## The store argument must be a COPY: writeTable() deletes and rewrites
## tables/table and re-consolidates the root metadata. Keep the copy on the
## same volume as tempdir() (#312).
## SDR_LIB, if set, is a library holding devel spatialdataR and Rarr, put
## first on .libPaths(). SDJ_SRC, if set, is a spatialDataJourneys checkout
## to load with pkgload; otherwise the installed package is used.

options(error = NULL)   # stop on error, whatever the profile sets
args <- commandArgs(TRUE)
if (!length(args) %in% 1:2)
    stop("usage: Rscript write_calls.R <copy of the store> [result.rds]")
store <- normalizePath(args[1])

lib <- Sys.getenv("SDR_LIB")
if (nzchar(lib)) .libPaths(c(normalizePath(lib, mustWork = TRUE), .libPaths()))
suppressMessages({
    src <- Sys.getenv("SDJ_SRC")
    if (nzchar(src)) pkgload::load_all(src, quiet = TRUE) else library(spatialDataJourneys)
    library(spatialdataR); library(SingleCellExperiment)
})
if (!exists("writeTable", asNamespace("spatialdataR")))
    stop("this spatialdataR has no writeTable(): install devel, or set SDR_LIB")
if (length(args) == 1 && normalizePath(xenpancStore()) == store)
    stop("refusing to write into the cached store")
cat("spatialdataR", as.character(packageVersion("spatialdataR")), "from",
    dirname(find.package("spatialdataR")), "\n")

res <- readRDS(if (length(args) == 2) args[2] else xenpancResult())
sd <- readSpatialData(store)
tbl <- table(sd)
cat("table:", nrow(tbl), "genes x", ncol(tbl), "cells;", ncol(res), "fitted\n")

## per-cell RCTD columns, NA for the cells that were not fitted
i <- match(colnames(tbl), colnames(res))
sc <- res$spot_class[i]
call <- ifelse(is.na(i), "not fitted",
        ifelse(sc %in% c("singlet", "doublet_certain"), res$first_type[i],
        ifelse(sc == "doublet_uncertain", "uncertain", "rejected")))
types <- colnames(res$weights)
tbl$rctd_call <- factor(call, levels = c(types, "uncertain", "rejected", "not fitted"))
tbl$rctd_class <- factor(sc)
tbl$rctd_first <- factor(res$first_type[i], levels = types)
tbl$rctd_second <- factor(res$second_type[i], levels = types)
tbl$rctd_tile <- factor(res$tile[i])
wu <- res$rctd_weights_unconfident
tbl$rctd_w_first <- wu[cbind(i, match(res$first_type[i], colnames(wu)))]
tbl$rctd_w_second <- wu[cbind(i, match(res$second_type[i], colnames(wu)))]
## a type name may hold spaces, "-" or "+" ("T cells CD4+"), which R's re-read
## would mangle: keep column names to letters, digits, "_" and "."
wname <- function(t) gsub("[^A-Za-z0-9_.]", "_", gsub("+", "pos", t, fixed = TRUE))
for (t in types) tbl[[paste0("rctd_w_", wname(t))]] <-
    unname(res$weights[i, t])
added <- grep("^rctd_", names(colData(tbl)), value = TRUE)
cat("adding", length(added), "columns:", paste(added, collapse = ", "), "\n")

## Workaround: writeTable() realizes DelayedArray assays but not reducedDims;
## anndataR then skips the DelayedMatrix centroids silently, leaving an
## empty obsm group without encoding attributes that cannot be re-read.
for (r in reducedDimNames(tbl)) reducedDim(tbl, r) <- as.matrix(reducedDim(tbl, r))
table(sd) <- tbl
t0 <- Sys.time()
writeTable(sd, i = 1)   # i = NULL fails in table(x, NULL) (#312)
cat(sprintf("writeTable: %.0f s\n", as.numeric(Sys.time() - t0, units = "secs")))

## round trip in R
t1 <- table(readSpatialData(store))
same <- vapply(added, function(a) identical(t1[[a]], tbl[[a]]), NA)
cat("re-read:", ncol(t1), "cells; added columns identical:", sum(same), "of", length(same), "\n")
if (!all(same)) print(added[!same])
cat("dimnames identical:", identical(dimnames(t1), dimnames(tbl)),
    "; counts identical:", isTRUE(all.equal(as(assay(t1, "X"), "CsparseMatrix"),
                                            as(assay(tbl, "X"), "CsparseMatrix"),
                                            check.attributes = FALSE, tolerance = 0)), "\n")
cat("centroids identical:", identical(as.matrix(reducedDim(t1, "spatial")),
                                     reducedDim(tbl, "spatial")), "\n")
print(table(rctd_call = t1$rctd_call, useNA = "ifany"))
