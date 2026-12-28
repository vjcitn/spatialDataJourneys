## Throughput of RCTD + SPLIT at several worker counts, measured on one
## tile in a fresh R process per setting. Memory is sampled from outside
## the process, so it includes the forked workers that RCTD starts, which
## an in-process measurement (.rss_mb()) cannot see.

#' Time and memory of one tile at several worker counts
#'
#' Fits one tile of a section with \code{\link{rctdSplitTiled}} once for
#' each value of \code{cores}, and reports elapsed time, peak memory and the
#' number of workers BiocParallel actually provided. Use it before a long
#' fit to choose \code{max_cores} in \code{\link{rctdParams}} and a tile
#' size for the machine at hand: the right values depend on the machine,
#' the panel and the reference, and are not portable between them.
#'
#' Each setting runs in its own new R process (through \pkg{callr}), so
#' that no setting inherits memory or cached state from another. While it
#' runs, the calling process reads every 2 s (\code{interval}) the resident
#' memory of the child and of all its descendants, plus system swap in use,
#' with \pkg{ps}. Both packages are on CRAN and run on Linux, macOS and
#' Windows. Resident memory is summed over processes; forked workers share
#' pages with their parent, so the sum overstates physical use, and is
#' best compared between settings rather than read as an absolute.
#'
#' On Windows, the Bioconductor spacexr parallelises with
#' \code{BiocParallel::MulticoreParam}, which cannot fork there and runs
#' serially; \code{effective_workers} is then 1 whatever \code{cores} says.
#'
#' The children call the \emph{installed} spatialDataJourneys, not a copy
#' loaded with \code{devtools::load_all()}.
#'
#' \strong{Random numbers.} RCTD draws cells at random to choose
#' \code{sigma}. Every child starts from the caller's random number state,
#' so set a seed before the call to make the run reproducible; all settings
#' then start from the same state, and \code{calls_agree} reports whether
#' they reached the same calls. If the caller has no random number state
#' yet, one draw is made to create it (unseeded).
#'
#' \strong{Keeping the machine awake.} A sleeping machine adds its sleep
#' to the elapsed time. On macOS, \code{keep_awake = TRUE} runs
#' \code{caffeinate -i} for the life of each child. Elsewhere it only
#' prints a reminder to set the power plan.
#'
#' @param x the section: a \code{SingleCellExperiment} such as
#'   \code{table()} of a SpatialData object.
#' @param reference a reference from \code{\link{cellTypeReference}}.
#' @param cores integer vector of worker counts to try, in order.
#' @param n_cells number of cells in the test tile: the cells nearest the
#'   median position in the maximum (square) distance, so the tile is a
#'   square. Ignored if \code{cells} is given.
#' @param cells optional names or indices of the cells to use instead.
#' @param rctd,split parameters as for \code{\link{rctdSplitTiled}};
#'   \code{rctd$max_cores} is replaced by each value of \code{cores}.
#' @param dir directory for each child's log and cache, one subdirectory
#'   \code{c<k>} per setting. Caches are deleted when a setting finishes,
#'   the logs are kept.
#' @param interval seconds between memory samples.
#' @param keep_awake see Details.
#' @param verbose print progress.
#' @return A \code{data.frame}, one row per setting, with columns
#'   \code{max_cores}, \code{effective_workers}, \code{cells} (in the
#'   tile), \code{fitted}, \code{create_s} and \code{run_s} (createRctd
#'   and runRctd), \code{elapsed_s} (the whole child, including R startup
#'   and SPLIT), \code{sigma}, \code{peak_rss_mb}, \code{peak_procs},
#'   \code{swap_start_mb}, \code{swap_end_mb}, \code{calls_agree} (calls
#'   identical to the first successful setting) and \code{error}. Also
#'   \code{est_section_min}: \code{(create_s + run_s)} scaled by
#'   \code{ncol(x) / cells}, a rough figure for the whole section that
#'   ignores how tiling and depth filtering change the per-cell cost.
#'   Attributes: \code{memory}, a list of the memory samples per setting
#'   (columns \code{t_s}, \code{rss_mb}, \code{procs}, \code{swap_mb}); and
#'   \code{system}, the OS, logical CPU count and total memory.
#' @seealso \code{\link{rctdParams}} for what \code{max_cores} trades.
#' @examples
#' ## Fitting even a simulated section takes about 20 s per setting plus R
#' ## startup in each child, so this is not run by R CMD check.
#' ## inst/scripts/timing/time-tile.R times a 10,000-cell tile of a real
#' ## section; its results on a Xenium 5K breast section are in README.md
#' ## there.
#' \donttest{
#' if (requireNamespace("spacexr", quietly = TRUE) &&
#'     requireNamespace("SPLIT", quietly = TRUE) &&
#'     requireNamespace("callr", quietly = TRUE) &&
#'     requireNamespace("ps", quietly = TRUE)) {
#'     toy <- readRDS(system.file("extdata", "toy", "toy_fit.rds",
#'                                package = "spatialDataJourneys"))
#'     ## the toy result carries RCTD columns; start from its counts alone
#'     sec <- SingleCellExperiment::SingleCellExperiment(
#'         list(counts = SummarizedExperiment::assay(toy$section, "counts")),
#'         reducedDims = SingleCellExperiment::reducedDims(toy$section))
#'     set.seed(1)
#'     tm <- rctdTiming(sec, toy$reference, cores = c(1, 2),
#'                      rctd = rctdParams(ref_UMI_min = 0))
#'     print(tm[, c("max_cores", "effective_workers", "run_s",
#'                  "peak_rss_mb", "calls_agree")])
#' }
#' }
#' @export
rctdTiming <- function(x, reference, cores = c(1L, 2L, 4L),
                       n_cells = 10000L, cells = NULL,
                       rctd = rctdParams(), split = splitParams(),
                       dir = tempfile("rctdTiming"), interval = 2,
                       keep_awake = TRUE, verbose = TRUE) {
    .needPkg("callr", "run each timing in a separate R process")
    .needPkg("ps", "measure the memory of each timing run")
    .needSpacexrFork()
    .assertCells(x)
    if (!is.numeric(cores) || !length(cores) || anyNA(cores) || any(cores < 1))
        stop("cores must be positive integers", call. = FALSE)
    cores <- as.integer(cores)

    xy <- .coordsOf(x)
    if (is.null(cells)) cells <- .centralCells(xy, n_cells)
    xt <- x[, cells]
    ## a delayed reducedDim does not survive serialisation to the child
    for (nm in SingleCellExperiment::reducedDimNames(xt))
        SingleCellExperiment::reducedDim(xt, nm) <-
            as.matrix(SingleCellExperiment::reducedDim(xt, nm))
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        stats::runif(1)
    seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)

    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    if (isTRUE(keep_awake) && !.canCaffeinate())
        message("keep_awake: no portable way to prevent sleep here; set the ",
                "power plan so the machine does not sleep during the runs")
    .say(verbose, "rctdTiming: %d cells, cores %s, logs in %s",
         ncol(xt), paste(cores, collapse = ","), dir)

    nk <- length(cores)
    rows <- vector("list", nk)
    mem <- vector("list", nk)
    calls <- vector("list", nk)
    for (k in seq_len(nk)) {
        nc <- cores[k]
        sub <- file.path(dir, sprintf("c%d", nc))
        dir.create(sub, showWarnings = FALSE)
        rk <- rctd; rk$max_cores <- nc
        run <- .timedChild(xt, reference, rk, split,
                           cache_dir = file.path(sub, "cache"),
                           log = file.path(sub, "run.log"), seed = seed,
                           interval = interval, keep_awake = keep_awake)
        unlink(file.path(sub, "cache"), recursive = TRUE)
        mem[[k]] <- run$mem
        r <- run$result
        if (!is.null(r)) calls[k] <- list(r$calls)
        rows[[k]] <- data.frame(
            max_cores = nc,
            effective_workers = if (is.null(r)) NA_integer_ else r$workers,
            cells = ncol(xt),
            fitted = if (is.null(r)) NA_integer_ else length(r$calls),
            create_s = if (is.null(r)) NA_real_ else r$create_s,
            run_s = if (is.null(r)) NA_real_ else r$run_s,
            elapsed_s = run$elapsed,
            sigma = if (is.null(r)) NA_real_ else r$sigma,
            peak_rss_mb = .peak(run$mem[, "rss_mb"]),
            peak_procs = as.integer(.peak(run$mem[, "procs"])),
            swap_start_mb = if (nrow(run$mem)) run$mem[1, "swap_mb"] else NA_real_,
            swap_end_mb = if (nrow(run$mem)) run$mem[nrow(run$mem), "swap_mb"]
                          else NA_real_,
            error = if (is.null(run$error)) NA_character_ else run$error,
            stringsAsFactors = FALSE)
        .say(verbose, "max_cores %d: %s", nc,
             if (is.null(r)) paste("failed:", run$error) else
             sprintf("%d workers, runRctd %.0f s, peak %.0f MB",
                     r$workers, r$run_s, rows[[k]]$peak_rss_mb))
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    ok <- which(!vapply(calls, is.null, logical(1)))
    out$calls_agree <- NA
    if (length(ok))
        out$calls_agree[ok] <- vapply(calls[ok], identical, logical(1),
                                      calls[[ok[1]]])
    out$est_section_min <- (out$create_s + out$run_s) * ncol(x) /
        out$cells / 60
    names(mem) <- sprintf("c%d", cores)
    attr(out, "memory") <- mem
    sm <- ps::ps_system_memory()
    attr(out, "system") <- list(os = Sys.info()[["sysname"]],
                                cpus = ps::ps_cpu_count(logical = TRUE),
                                memory_mb = sm[["total"]] / 2^20,
                                dir = dir)
    out
}

## The n cells nearest the median position in the maximum distance, so the
## selection is a square: the shape of a tile.
.centralCells <- function(xy, n) {
    n <- min(as.integer(n), nrow(xy))
    ctr <- apply(xy, 2, stats::median)
    d <- pmax(abs(xy[, 1] - ctr[1]), abs(xy[, 2] - ctr[2]))
    sort(order(d)[seq_len(n)])
}

.peak <- function(v) {
    if (length(v) && any(!is.na(v))) max(v, na.rm = TRUE) else NA_real_
}

.canCaffeinate <- function()
    Sys.info()[["sysname"]] == "Darwin" && nzchar(Sys.which("caffeinate"))

## Resident memory of a process and all its descendants, and swap in use.
## A process that exits between listing and reading contributes nothing.
.treeMemory <- function(h) {
    kids <- tryCatch(ps::ps_children(h, recursive = TRUE),
                     error = function(e) list())
    procs <- c(list(h), kids)
    rss <- vapply(procs, function(p)
        tryCatch(ps::ps_memory_info(p)[["rss"]], error = function(e) NA_real_),
        numeric(1))
    swap <- tryCatch(ps::ps_system_swap()[["used"]],
                     error = function(e) NA_real_)
    c(rss_mb = sum(rss, na.rm = TRUE) / 2^20, procs = sum(!is.na(rss)),
      swap_mb = swap / 2^20)
}

## What runs in the child. Self-contained: callr serialises it with its
## environment reset, so it names everything through `::`.
.timingChildFun <- function(xt, reference, rctd, split, cache_dir, seed) {
    nc <- rctd$max_cores
    workers <- if (requireNamespace("BiocParallel", quietly = TRUE))
        withCallingHandlers(
            BiocParallel::bpnworkers(BiocParallel::MulticoreParam(nc)),
            warning = function(w) {
                message("BiocParallel: ", conditionMessage(w))
                invokeRestart("muffleWarning")
            }) else NA_integer_
    message(sprintf("max_cores %d: effective workers %d (%s)", nc, workers,
                    Sys.info()[["sysname"]]))
    assign(".Random.seed", seed, envir = globalenv())
    fit <- spatialDataJourneys::rctdSplitTiled(
        xt, reference, tiles = spatialDataJourneys::tileGrid(1L, 1L),
        rctd = rctd, split = split,
        cache = spatialDataJourneys::tileCache(cache_dir, resume = FALSE),
        verbose = TRUE)
    td <- S4Vectors::metadata(fit)$tiles
    cd <- SummarizedExperiment::colData(fit)
    list(workers = as.integer(workers), create_s = sum(td$create_s),
         run_s = sum(td$run_s), sigma = td$sigma[1],
         calls = stats::setNames(paste(cd$spot_class, cd$first_type,
                                       cd$second_type), colnames(fit)))
}

## Run .timingChildFun in a new R process and sample its memory tree.
.timedChild <- function(xt, reference, rctd, split, cache_dir, log, seed,
                        interval, keep_awake) {
    t0 <- Sys.time()
    p <- callr::r_bg(.timingChildFun,
                     args = list(xt = xt, reference = reference, rctd = rctd,
                                 split = split, cache_dir = cache_dir,
                                 seed = seed),
                     stdout = log, stderr = "2>&1", supervise = TRUE)
    on.exit(if (p$is_alive()) p$kill_tree(), add = TRUE)
    awake <- NULL
    if (isTRUE(keep_awake) && .canCaffeinate()) {
        awake <- processx::process$new("caffeinate",
                                       c("-i", "-w", p$get_pid()))
        on.exit(if (awake$is_alive()) awake$kill(), add = TRUE)
    }
    h <- p$as_ps_handle()
    cap <- 1024L
    m <- matrix(NA_real_, cap, 4L,
                dimnames = list(NULL, c("t_s", "rss_mb", "procs", "swap_mb")))
    n <- 0L
    repeat {
        if (n == cap) {                 # double the buffer, keep the samples
            m <- rbind(m, matrix(NA_real_, cap, 4L))
            cap <- 2L * cap
        }
        n <- n + 1L
        m[n, ] <- c(as.numeric(difftime(Sys.time(), t0, units = "secs")),
                    .treeMemory(h))
        p$wait(timeout = interval * 1000)
        if (!p$is_alive()) break
    }
    p$wait()
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    res <- tryCatch(p$get_result(), error = function(e) e)
    err <- NULL
    if (inherits(res, "error")) {
        err <- conditionMessage(if (!is.null(res$parent)) res$parent else res)
        res <- NULL
    }
    list(result = res, error = err, elapsed = elapsed,
         mem = m[seq_len(n), , drop = FALSE])
}
