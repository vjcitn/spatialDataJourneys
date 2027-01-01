## RCTD + SPLIT on a whole HER2+ Xenium section, Rep1 or Rep2, with three
## references, one after another: Flex (17 types), Wu celltype_major (9),
## Wu celltype_minor (29). The settings are those of Rep1's first fits
## (2026-12-18, a script outside the repo), so the two sections are
## fitted alike.
##
##   SDJ_SECTION=her2posRep2 SDJ_CORES=8 /usr/bin/time -v \
##       Rscript her2pos-rctd.R > her2posRep2_rctd.log 2>&1
##
## Run it from an empty working directory: the caches and results go there.
##
## The references come from her2posFlexReference() (182 MB) and
## wuReference() (405 MB), downloaded from OSN into the BiocFileCache on
## first use, MD5 checked. Both were built by
## inst/scripts/references/build_breast_refs.R. The Wu file carries both
## label levels; wu and wu_minor are fitted from it with labelCol set to
## celltype_major and celltype_minor. Counts and labels are identical to
## the Rep1 fits' references, so Rep1's settings are reproduced exactly.
##
## Environment (no default; the script stops if it is unset):
##   SDJ_SECTION  her2pos (Rep1, her2posStore(), 3.7 GB) or her2posRep2
##                (Rep2, her2posRep2Store(), 3.3 GB): the store getter's
##                prefix, as in listResults()$section. Outputs are named by it.
##   SDJ_CORES    RCTD workers (max_cores). Memory scales with cells per
##                worker, not worker count; 5x4 tiles give ~6,000 cells each.
## Optional:
##   SDJ_REF_DIR  a directory holding local copies of ref_her2pos_flex.rds
##                and ref_wu_major_minor.rds, used instead of the getters
##                (same MD5s required)
##   SDJ_REFS     comma-separated subset of flex,wu,wu_minor (default all,
##                in that order)
##   SDJ_SUBSET   a cell count: fit only the first n cells, for a smoke test.
##                Results are then named *_subset<n>_*, so they cannot be
##                mistaken for the whole section.
##
## The store comes from the section's getter (from OSN on first use, into
## the BiocFileCache; MD5 checked).
##
## Resumable: each reference has its own tile cache (cache_<ref>/); rerun
## the same command after an interruption. A reference whose result file
## exists is skipped. One reference failing does not stop the others; the
## exit status is 1 if any failed.
##
## Stochastic steps (RCTD's sigma sample; reference downsampling of types
## above 10,000 cells, i.e. Wu's T-cells and Cancer Epithelial, per tile):
## the stream is seeded with set.seed(20261218) before each reference, as
## each of Rep1's first fits was seeded in its own process.
##
## Outputs, per reference <r> (<s> = SDJ_SECTION, <v> = spatialDataJourneys
## version):
##   <s>_<r>_<v>.rds   the result of rctdSplitTiled()
##   <s>_<r>_<v>_session.txt
## and <s>_rctd_summary.tsv, one row per reference. Caches are
## cache_<s>_<r>/, so both sections can share a working directory.

need <- function(v) {
    x <- Sys.getenv(v)
    if (!nzchar(x)) stop(v, " is not set")
    x
}
options(error = function() quit(save = "no", status = 1L), width = 120)
suppressPackageStartupMessages({
    library(spatialDataJourneys); library(spatialdataR)
    library(SingleCellExperiment)
})
if (packageVersion("spatialDataJourneys") < "0.0.33")
    stop("needs spatialDataJourneys >= 0.0.33 (reference getters; results that saveRDS() accepts)")

section <- need("SDJ_SECTION")
stores <- c(her2pos = "her2posStore", her2posRep2 = "her2posRep2Store")
if (!section %in% names(stores))
    stop("SDJ_SECTION must be one of: ", paste(names(stores), collapse = ", "))
ref_dir <- Sys.getenv("SDJ_REF_DIR")
cores   <- as.integer(need("SDJ_CORES"))
if (is.na(cores) || cores < 1L) stop("SDJ_CORES must be a positive integer")
refs <- strsplit(Sys.getenv("SDJ_REFS", "flex,wu,wu_minor"), ",")[[1]]
## each fit: the file it reads and the label column it fits at
spec <- data.frame(row.names = c("flex", "wu", "wu_minor"),
                   file  = c("ref_her2pos_flex.rds", "ref_wu_major_minor.rds",
                             "ref_wu_major_minor.rds"),
                   label = c("Annotation", "celltype_major", "celltype_minor"))
md5 <- c(ref_her2pos_flex.rds   = "6104e6c400b755051c4533836bd5ae76",
         ref_wu_major_minor.rds = "fa465d2fcfd19a075bd8121f82561164")
getter <- c(ref_her2pos_flex.rds = "her2posFlexReference",
            ref_wu_major_minor.rds = "wuReference")
bad <- setdiff(refs, rownames(spec))
if (length(bad)) stop("unknown reference(s): ", paste(bad, collapse = ", "))
need_files <- unique(spec[refs, "file"])
if (nzchar(ref_dir)) {
    paths <- setNames(file.path(ref_dir, need_files), need_files)
    miss <- paths[!file.exists(paths)]
    if (length(miss)) stop("not found: ", paste(miss, collapse = ", "))
    wrong <- need_files[tools::md5sum(paths) != md5[need_files]]
    if (length(wrong))
        stop("MD5 mismatch for ", paste(wrong, collapse = ", "),
             ": not the references built by build_breast_refs.R")
} else {
    ## the getters check the MD5 before caching
    paths <- vapply(need_files, function(f) match.fun(getter[[f]])(), "")
}
cat("references:\n"); print(data.frame(file = names(paths), path = unname(paths)),
                             row.names = FALSE)

x <- table(readSpatialData(match.fun(stores[[section]])(), images = FALSE, labels = FALSE,
                           shapes = FALSE, points = FALSE))
subset_n <- Sys.getenv("SDJ_SUBSET")
tag <- ""
if (nzchar(subset_n)) {
    n <- as.integer(subset_n)
    x <- x[, seq_len(min(n, ncol(x)))]
    tag <- sprintf("_subset%d", ncol(x))
}
cat("section:", section, ",", nrow(x), "genes x", ncol(x), "cells\n")
cat("references:", paste(refs, collapse = ", "), "; cores:", cores, "\n\n")

ver <- as.character(packageVersion("spatialDataJourneys"))
summ <- data.frame(reference = refs, status = NA_character_, minutes = NA_real_,
                   fitted = NA_integer_, singlet = NA_integer_,
                   doublet_certain = NA_integer_, doublet_uncertain = NA_integer_,
                   reject = NA_integer_, file = NA_character_)
for (i in seq_along(refs)) {
    r <- refs[i]
    out <- sprintf("%s%s_%s_%s.rds", section, tag, r, ver)
    summ$file[i] <- out
    cat("==== ", r, " (", format(Sys.time()), ")\n", sep = "")
    if (file.exists(out)) {
        cat("result exists, skipped:", out, "\n\n")
        res <- readRDS(out)
        summ$status[i] <- "existing"
    } else {
        t0 <- Sys.time()
        res <- tryCatch({
            ref <- readRDS(paths[[spec[r, "file"]]])
            S4Vectors::metadata(ref)$labelCol <- spec[r, "label"]
            cat("reference", spec[r, "file"], "at", spec[r, "label"], "\n")
            print(validateReference(ref, rownames(x), rctdParams(ref_UMI_min = 25)))
            set.seed(20261218)   # RCTD samples cells for sigma and downsamples
            rctdSplitTiled(x, ref,
                           tiles = tileGrid(5L, 4L),
                           rctd  = rctdParams(ref_UMI_min = 25, max_cores = cores),
                           split = splitParams(),
                           cache = tileCache(sprintf("cache_%s%s_%s", section, tag, r)))
        }, error = function(e) {
            cat("FAILED:", conditionMessage(e), "\n\n")
            NULL
        })
        if (is.null(res)) { summ$status[i] <- "failed"; next }
        summ$minutes[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
        saveRDS(res, out)
        writeLines(capture.output(sessionInfo()), sub("\\.rds$", "_session.txt", out))
        summ$status[i] <- "fitted"
    }
    sc <- table(factor(res$spot_class, c("singlet", "doublet_certain",
                                         "doublet_uncertain", "reject")))
    summ$fitted[i] <- ncol(res)
    summ[i, names(sc)] <- as.integer(sc)
    cat(r, ": ", ncol(res), " of ", ncol(x), " cells fitted",
        if (!is.na(summ$minutes[i])) sprintf(" in %.1f min", summ$minutes[i]),
        "\n", sep = "")
    print(sc)
    print(sort(table(res$first_type), decreasing = TRUE))
    print(journey(res))
    cat("\n")
    rm(res); suppressWarnings(rm(ref)); invisible(gc())   # one reference in memory at a time
}
write.table(summ, sprintf("%s%s_rctd_summary.tsv", section, tag), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE)
if (any(summ$status == "failed")) quit(save = "no", status = 1L)
