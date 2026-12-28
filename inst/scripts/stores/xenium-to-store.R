## From a 10x Xenium bundle (outs zip) to a zipped SpatialData Zarr store,
## ready to put on OSN behind a cachedZarrStore() getter, with a provenance
## record written as it runs, so the recipe never has to be inferred.
##
##   SDJ_SDIO_PY=/path/to/python \
##   Rscript xenium-to-store.R --zip BUNDLE_outs.zip --workdir NEW_DIR \
##       --store NAME.zarr [--source-url URL] [--keep-bundle]
##
## SDJ_SDIO_PY names a Python with spatialdata-io (and so spatialdata,
## zarr >= 3); the script stops if it is unset. --workdir must not exist:
## it receives the extracted bundle (deleted at the end unless
## --keep-bundle), the store, NAME.zarr.zip and the records
## provenance.json and provenance.md. Run it outside the workdir.
##
## Steps, each recorded in provenance.json:
##  1. size and MD5 of the bundle zip;
##  2. experiment.xenium read straight from the zip;
##  3. extract, refusing absolute or "../" member paths, and skipping the
##     z-stack (morphology.ome.tif) and transcripts.csv.gz, which xenium()
##     does not read;
##  4. xenium-to-zarr.py: spatialdata_io.xenium() with its defaults, then
##     write; images are included (morphology_focus, morphology_mip);
##  5. validate in R: the store opens with spatialdataR, and its cell,
##     gene, transcript and boundary counts match the bundle's own files;
##  6. zip the store (single top-level directory NAME.zarr, as
##     cachedZarrStore() expects), MD5 it, and check the archive lists
##     every store file at its size.
## Needs R packages jsonlite, arrow, spatialdataR; system zip and unzip.

suppressPackageStartupMessages({
    library(jsonlite)
})
## Any error ends the run with a non-zero status, even when a profile sets
## options(error = recover), under which Rscript would carry on past stop().
options(error = function() quit(save = "no", status = 1L))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
    i <- match(paste0("--", name), args)
    if (is.na(i)) return(default)
    if (i == length(args) || startsWith(args[i + 1L], "--"))
        stop("--", name, " needs a value", call. = FALSE)
    args[i + 1L]
}
flag <- function(name) paste0("--", name) %in% args

zip_in  <- opt("zip");  workdir <- opt("workdir");  store_name <- opt("store")
src_url <- opt("source-url", NA_character_)
if (is.null(zip_in) || is.null(workdir) || is.null(store_name))
    stop("usage: Rscript xenium-to-store.R --zip BUNDLE.zip --workdir NEW_DIR",
         " --store NAME.zarr [--source-url URL] [--keep-bundle]", call. = FALSE)
if (!grepl("\\.zarr$", store_name) || grepl("/", store_name))
    stop("--store must be a bare name ending in .zarr", call. = FALSE)
py <- Sys.getenv("SDJ_SDIO_PY")
if (!nzchar(py)) stop("set SDJ_SDIO_PY to a Python with spatialdata-io",
                      call. = FALSE)
if (!file.exists(zip_in)) stop("no such file: ", zip_in, call. = FALSE)
if (file.exists(workdir)) stop("--workdir must not exist: ", workdir,
                               call. = FALSE)
for (tool in c("zip", "unzip"))
    if (!nzchar(Sys.which(tool))) stop("needs system ", tool, call. = FALSE)
for (p in c("arrow", "spatialdataR"))
    if (!requireNamespace(p, quietly = TRUE)) stop("needs R package ", p,
                                                   call. = FALSE)

## The helper sits beside this script.
here <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    dirname(normalizePath(f[1L]))
})
helper <- file.path(here, "xenium-to-zarr.py")
stopifnot(file.exists(helper))

zip_in  <- normalizePath(zip_in)
dir.create(workdir, recursive = TRUE)
workdir <- normalizePath(workdir)
rec <- list(started = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
            bundle = list(file = basename(zip_in), source_url = src_url))
save_rec <- function()
    write_json(rec, file.path(workdir, "provenance.json"),
               auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
step <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
timed <- function(expr) {
    t0 <- proc.time()[["elapsed"]]
    v <- expr
    attr(v, "secs") <- round(proc.time()[["elapsed"]] - t0, 1)
    v
}

## 1. the bundle -----------------------------------------------------------
step("MD5 of the bundle")
rec$bundle$bytes <- file.size(zip_in)
rec$bundle$md5 <- unname(tools::md5sum(zip_in))
listing <- utils::unzip(zip_in, list = TRUE)
rec$bundle$members <- nrow(listing)
save_rec()

## 2. experiment.xenium, from the zip -------------------------------------
exp_member <- grep("(^|/)experiment\\.xenium$", listing$Name, value = TRUE)
if (length(exp_member) != 1L)
    stop("expected one experiment.xenium in the zip, found ",
         length(exp_member), call. = FALSE)
prefix <- sub("experiment\\.xenium$", "", exp_member)   # e.g. "outs/"
con <- unz(zip_in, exp_member)
xen <- fromJSON(paste(readLines(con, warn = FALSE), collapse = "\n"))
close(con)
keep <- c("run_name", "region_name", "preservation_method", "num_cells",
          "transcripts_per_cell", "panel_name", "panel_num_targets_predesigned",
          "panel_num_targets_custom", "instrument_sn", "instrument_sw_version",
          "analysis_sw_version", "experiment_uuid", "cassette_uuid",
          "slide_id", "pixel_size", "run_start_time")
rec$experiment <- xen[intersect(keep, names(xen))]
step(sprintf("experiment.xenium: %s, %s cells, %s", xen$run_name,
             format(xen$num_cells, big.mark = ",", scientific = FALSE), xen$analysis_sw_version))
save_rec()

## 3. extract ---------------------------------------------------------------
bad <- grepl("^/|(^|/)\\.\\.(/|$)", listing$Name)
if (any(bad)) stop("refusing unsafe member paths: ",
                   paste(head(listing$Name[bad]), collapse = ", "), call. = FALSE)
skip <- paste0(prefix, c("morphology.ome.tif", "transcripts.csv.gz"))
skip <- intersect(skip, listing$Name)
bundle_dir <- file.path(workdir, "bundle")
step("extracting (skipping ", paste(basename(skip), collapse = ", "), ")")
ex <- timed(system2("unzip", c("-q", shQuote(zip_in), if (length(skip))
                    c("-x", shQuote(skip)), "-d", shQuote(bundle_dir))))
if (ex != 0L) stop("unzip failed", call. = FALSE)
outs <- file.path(bundle_dir, sub("/$", "", prefix))
if (!nzchar(prefix)) outs <- bundle_dir
rec$extract <- list(skipped = basename(skip), secs = attr(ex, "secs"))
save_rec()

## 4. convert (the one Python step) ---------------------------------------
store <- file.path(workdir, store_name)
partial <- paste0(store, ".partial")
pyrec <- file.path(workdir, "xenium-to-zarr.json")
step("spatialdata_io.xenium() via ", py)
rc <- timed(system2(py, c("-I", shQuote(helper), shQuote(outs),
                          shQuote(partial), shQuote(pyrec))))
if (rc != 0L) stop("conversion failed; ", partial, " left for inspection",
                   call. = FALSE)
if (!file.rename(partial, store)) stop("could not rename ", partial,
                                         call. = FALSE)
rec$conversion <- c(fromJSON(pyrec), list(wall_s = attr(rc, "secs")))
save_rec()

## 5. validate ------------------------------------------------------------
step("validating")
suppressPackageStartupMessages(library(spatialdataR))
sd <- readSpatialData(store)
tab <- table(sd)
store_files <- list.files(store, recursive = TRUE, all.files = TRUE)
## Rows of a parquet file, or of every part under a directory, summed over
## row groups: Xenium 1.0.1's transcripts.parquet (fastparquet 1.0.0) has a
## footer total of 1,000,000 against 42,638,083 rows in its 43 row groups,
## and arrow's nrow() trusts the footer.
pq_rows <- function(path) {
    files <- if (dir.exists(path)) list.files(path, "\\.parquet$",
        recursive = TRUE, full.names = TRUE) else path
    sum(vapply(files, function(f) {
        r <- arrow::ParquetFileReader$create(f)
        sum(vapply(seq_len(r$num_row_groups) - 1L, function(i)
            as.numeric(r$ReadRowGroup(i, 0L)$num_rows), numeric(1)))
    }, numeric(1)))
}
pq <- function(f) pq_rows(file.path(outs, f))
n_tx_store <- pq_rows(file.path(store, "points", "transcripts",
                                "points.parquet"))
chk <- list(
    cells_table_vs_experiment = c(ncol(tab), xen$num_cells),
    cells_table_vs_cells_parquet = c(ncol(tab), pq("cells.parquet")),
    transcripts_store_vs_bundle = c(n_tx_store, pq("transcripts.parquet")),
    cell_boundaries_vs_bundle = c(
        pq_rows(file.path(store, "shapes", "cell_boundaries",
                          "shapes.parquet")),
        length(unique(arrow::read_parquet(
            file.path(outs, "cell_boundaries.parquet"),
            col_select = "cell_id")$cell_id))))
ok <- vapply(chk, function(v) isTRUE(v[1L] == v[2L]), logical(1))
rec$store <- list(
    name = store_name,
    spatialdataR = format(packageVersion("spatialdataR")),
    files = length(store_files),
    bytes = sum(file.size(file.path(store, store_files))),
    images = imageNames(sd), labels = labelNames(sd),
    points = pointNames(sd), shapes = shapeNames(sd),
    table = list(class = class(tab)[1L], genes = nrow(tab), cells = ncol(tab),
                 assays = SummarizedExperiment::assayNames(tab),
                 colData = names(SummarizedExperiment::colData(tab)),
                 total_counts = sum(SummarizedExperiment::assay(tab, 1L))),
    transcripts = n_tx_store,
    checks = lapply(names(chk), function(n)
        list(check = n, store = chk[[n]][1L], bundle = chk[[n]][2L],
             ok = ok[[n]])))
save_rec()
for (n in names(chk)) step(sprintf("  %-30s %12s %12s  %s", n,
    format(chk[[n]][1L], big.mark = ",", scientific = FALSE), format(chk[[n]][2L], big.mark = ",", scientific = FALSE),
    if (ok[[n]]) "ok" else "MISMATCH"))
if (!all(ok)) stop("validation failed; the store is kept but not zipped",
                   call. = FALSE)

## 6. zip -----------------------------------------------------------------
zip_out <- file.path(workdir, paste0(store_name, ".zip"))
step("zipping ", basename(zip_out))
old <- setwd(workdir)
zs <- timed(system2("zip", c("-r", "-q", "-X", shQuote(basename(zip_out)),
                            shQuote(store_name))))
setwd(old)
if (zs != 0L) stop("zip failed", call. = FALSE)
zl <- utils::unzip(zip_out, list = TRUE)
zl <- zl[!grepl("/$", zl$Name), ]
want <- data.frame(Name = file.path(store_name, store_files),
                   Length = file.size(file.path(store, store_files)))
m <- merge(want, zl[, c("Name", "Length")], by = "Name", all = TRUE,
           suffixes = c(".store", ".zip"))
zip_ok <- nrow(m) == nrow(want) && isTRUE(all(m$Length.store == m$Length.zip))
rec$zip <- list(file = basename(zip_out), bytes = file.size(zip_out),
                md5 = unname(tools::md5sum(zip_out)), files = nrow(zl),
                matches_store = zip_ok, secs = attr(zs, "secs"))
save_rec()
if (!zip_ok) stop("the zip does not list every store file at its size",
                  call. = FALSE)

if (!flag("keep-bundle")) {
    unlink(bundle_dir, recursive = TRUE)
    rec$extract$deleted <- TRUE
}
rec$finished <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
save_rec()

## provenance.md: tables to paste into the store's make-*.md recipe ------
gb <- function(b) sprintf("%s bytes (log10 %.2f)",
                          format(b, big.mark = ",", scientific = FALSE),
                          log10(b))
v <- rec$conversion$versions
md <- c(
    sprintf("# %s", store_name), "",
    "## Source bundle", "", "| | |", "|---|---|",
    sprintf("| file | `%s` |", rec$bundle$file),
    sprintf("| URL | %s |", if (is.na(src_url)) "not given" else
        paste0("`", src_url, "`")),
    sprintf("| size | %s |", gb(rec$bundle$bytes)),
    sprintf("| MD5 | `%s` |", rec$bundle$md5),
    sprintf("| run | %s |", xen$run_name),
    sprintf("| cells (experiment.xenium) | %s |",
            format(xen$num_cells, big.mark = ",", scientific = FALSE)),
    sprintf("| panel | %s |", xen$panel_name),
    sprintf("| analysis | %s |", xen$analysis_sw_version), "",
    "## Conversion", "",
    sprintf("`%s`, then `%s`, run by `inst/scripts/stores/xenium-to-store.R`",
            rec$conversion$call, rec$conversion$then),
    sprintf("from %s to %s on %s (%d CPUs).", rec$started, rec$finished,
            rec$conversion$platform, rec$conversion$cpu_count), "",
    "| | |", "|---|---|",
    sprintf("| %s | %s |", names(v), vapply(v, function(x)
        if (is.null(x)) "-" else x, "")),
    sprintf("| read / write | %.0f s / %.0f s |", rec$conversion$read_s,
            rec$conversion$write_s),
    sprintf("| peak RSS | %.1f GB |", rec$conversion$peak_rss_bytes / 1e9),
    sprintf("| skipped on extract | %s |",
            paste0("`", rec$extract$skipped, "`", collapse = ", ")), "",
    "## Store", "",
    sprintf("%d files, %s. Table: %s, %d genes x %s cells, %s counts.",
            rec$store$files, gb(rec$store$bytes), rec$store$table$class,
            rec$store$table$genes,
            format(rec$store$table$cells, big.mark = ",", scientific = FALSE),
            format(rec$store$table$total_counts, big.mark = ",", scientific = FALSE)),
    sprintf("Elements: images %s; labels %s; points %s; shapes %s.",
            paste(rec$store$images, collapse = ", "),
            paste(rec$store$labels, collapse = ", "),
            paste(rec$store$points, collapse = ", "),
            paste(rec$store$shapes, collapse = ", ")), "",
    "| check | store | bundle | |", "|---|---:|---:|---|",
    vapply(rec$store$checks, function(k) sprintf("| %s | %s | %s | %s |",
        k$check, format(k$store, big.mark = ",", scientific = FALSE),
        format(k$bundle, big.mark = ",", scientific = FALSE), if (k$ok) "ok" else "MISMATCH"), ""),
    "", "## Archive", "", "| | |", "|---|---|",
    sprintf("| file | `%s` |", rec$zip$file),
    sprintf("| size | %s |", gb(rec$zip$bytes)),
    sprintf("| MD5 | `%s` |", rec$zip$md5),
    sprintf("| files | %d, all matching the store in name and size |",
            rec$zip$files))
writeLines(md, file.path(workdir, "provenance.md"))
step(sprintf("done: %s, %s, MD5 %s", basename(zip_out),
             gb(rec$zip$bytes), rec$zip$md5))
