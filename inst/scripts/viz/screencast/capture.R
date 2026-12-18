## Run the screencast's R commands (cmds.txt, one per line) and save each
## command with its printed output as JSON, for compose.py to type out.
##
##   Rscript capture.R cmds.txt session.json
##
## Run from a directory holding XZARR_calls (written by ../write_calls.R)
## and section_tx (written by ../section_tx.R), or symlinks to them.
## SDR_LIB, if set, is a library with devel spatialdataR (needed to read
## the Zarr v3 store written by writeTable()); SDJ_SRC, if set, is a
## spatialDataJourneys checkout to load with pkgload.

args <- commandArgs(TRUE)
if (length(args) != 2) stop("usage: Rscript capture.R cmds.txt session.json")
lib <- Sys.getenv("SDR_LIB")
if (nzchar(lib)) .libPaths(c(normalizePath(lib, mustWork = TRUE), .libPaths()))
src <- Sys.getenv("SDJ_SRC")
if (nzchar(src)) suppressMessages(pkgload::load_all(src, quiet = TRUE))
cmds <- readLines(args[1])
out <- vector("list", length(cmds))
options(width = 92)
for (i in seq_along(cmds)) {
    txt <- suppressMessages(capture.output({
        for (e in parse(text = cmds[i])) {
            r <- withVisible(eval(e, globalenv()))
            if (r$visible) print(r$value)
        }
    }))
    out[[i]] <- list(cmd = cmds[i], out = txt)
}
jsonlite::write_json(out, args[2], auto_unbox = TRUE, pretty = TRUE)
