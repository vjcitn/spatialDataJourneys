## ---------------------------------------------------------------------
## The reference: minimal payload, bound to its provenance.
##
## A SummarizedExperiment with a single counts assay and a single label
## column, nothing else. Everything that made the reference what it is --
## which label column was chosen, what was dropped, how counts were
## recovered, how integral the values are -- lives in the journey, because
## each of those decisions is a way the downstream fit can fail quietly.
## ---------------------------------------------------------------------

#' Assemble a minimal cell type reference bound to its provenance
#'
#' Strips a reference down to what reference-based deconvolution actually
#' consumes -- a counts matrix and one label per cell -- and records in the
#' journey the decisions that produced it.
#'
#' Integrality is recorded but not required. A reference assembled from
#' several platforms typically carries estimated, non-integer counts from
#' its plate-based constituents, which is legitimate: RCTD needs
#' within-cell proportionality, not integers, and is called downstream with
#' \code{require_int = FALSE}. What matters is that values are finite,
#' non-negative, and named in both dimensions.
#'
#' @param counts gene x cell matrix, sparse or dense, with both dimnames.
#' @param labels cell type per cell, coercible to factor, length
#'   \code{ncol(counts)}.
#' @param source character description of where the reference came from: a
#'   file, an accession, a publication. Recorded verbatim in the journey.
#' @param drop_types cell types to remove, e.g. a type the panel cannot
#'   distinguish. Removed before any count is taken.
#' @param labelCol name to give the label column in \code{colData}.
#' @param notes further provenance worth keeping, as a character vector.
#' @param derivation how the counts were obtained, when they were not read
#'   as counts directly; see \code{\link{seuratToReference}}.
#' @return A \linkS4class{SummarizedExperiment} with one \code{counts}
#'   assay, one label column, and a journey.
#' @seealso \code{\link{seuratToReference}} to recover counts from a Seurat
#'   object, \code{\link{validateReference}} to check the reference against
#'   a panel before committing to a long fit.
#' @examples
#' m <- matrix(rpois(60, 3), 10, 6,
#'             dimnames = list(paste0("g", 1:10), paste0("c", 1:6)))
#' ref <- cellTypeReference(m, rep(c("A", "B"), each = 3), source = "toy")
#' journey(ref)
#' @export
cellTypeReference <- function(counts, labels, source,
                              drop_types = character(),
                              labelCol = "cell_type",
                              notes = character(),
                              derivation = "supplied as counts") {
    if (is.null(rownames(counts)) || is.null(colnames(counts)))
        stop("counts must have both dimnames", call. = FALSE)
    if (length(labels) != ncol(counts))
        stop("labels has length ", length(labels), " but counts has ",
             ncol(counts), " columns", call. = FALSE)
    if (missing(source) || !length(source))
        stop("source is required: a reference without provenance is the ",
             "thing this package exists to prevent", call. = FALSE)

    lab <- factor(labels)
    keep <- !is.na(lab) & !(as.character(lab) %in% drop_types)
    n_dropped_na <- sum(is.na(lab))
    n_dropped_type <- sum(!is.na(lab) & as.character(lab) %in% drop_types)
    m <- .asDgC(counts[, keep, drop = FALSE])
    lab <- droplevels(lab[keep])

    m@x[!is.finite(m@x)] <- 0
    m <- Matrix::drop0(m)
    if (any(m@x < 0))
        stop("counts contain negative values; Pearson residuals or scaled ",
             "data cannot be used as a reference", call. = FALSE)

    frac_int <- if (length(m@x)) mean(abs(m@x %% 1) < 1e-6) else 1
    dep <- Matrix::colSums(m)
    tab <- table(lab)

    se <- SummarizedExperiment::SummarizedExperiment(
        assays  = list(counts = m),
        colData = S4Vectors::DataFrame(
            lab, row.names = colnames(m)))
    colnames(SummarizedExperiment::colData(se)) <- labelCol
    S4Vectors::metadata(se)$labelCol <- labelCol

    se <- .step(se, "cellTypeReference", c(
        sprintf("source=%s", paste(source, collapse = " ")),
        sprintf("derivation=%s", derivation),
        sprintf("%d genes x %d cells", nrow(m), ncol(m)),
        sprintf("%d types: %s", nlevels(lab),
                paste(sprintf("%s=%d", names(tab), as.integer(tab)),
                      collapse = ",")),
        sprintf("dropped %d NA-label, %d in drop_types(%s)",
                n_dropped_na, n_dropped_type,
                paste(drop_types, collapse = ",")),
        sprintf("values %.1f%% integer; depth median %.0f max %.0f",
                100 * frac_int, stats::median(dep), max(dep)),
        notes))
    se
}

#' Recover a reference from a Seurat object
#'
#' An \code{SCTransform}'d object usually never had \code{NormalizeData}
#' run on its RNA assay, so its \code{data} layer may simply \emph{be} the
#' raw counts. Inverting a normalisation that never happened produces
#' values around \code{e^42}, which then passes every downstream check
#' until the fit is nonsense. This function detects which case holds
#' instead of assuming, and records the finding in the journey.
#'
#' The \code{counts} layer is preferred when populated, whether or not its
#' values are integers. Otherwise the \code{data} layer is classified by
#' its maximum: above \code{log_max} it is on a count scale and is used
#' as-is; below, it is log-normalised and is inverted using
#' \code{nCount_RNA}.
#'
#' @param x a Seurat object, or a path to an \code{.rds} holding one.
#' @param labelCol column of the object's metadata holding cell types. An
#'   object often carries several candidates at different granularities;
#'   naming the wrong one is silent, so it is required.
#' @param drop_types,notes passed to \code{\link{cellTypeReference}}.
#' @param assay Seurat assay to read.
#' @param log_max maximum value above which a \code{data} layer is taken to
#'   be on a count scale rather than log-normalised.
#' @param verbose report each decision as it is made.
#' @return A reference as built by \code{\link{cellTypeReference}}, with a
#'   \code{fidelity} entry in its journey: the median ratio of recovered
#'   per-cell totals to \code{nCount_RNA}, which should be near 1.
#' @export
seuratToReference <- function(x, labelCol, drop_types = character(),
                              notes = character(), assay = "RNA",
                              log_max = 30, verbose = TRUE) {
    .needPkg("SeuratObject", "read a Seurat object")
    if (is.character(x) && length(x) == 1L) {
        .say(verbose, "reading %s", x)
        x <- readRDS(x)
    }
    md <- x[[]]
    if (!labelCol %in% colnames(md))
        stop("labelCol '", labelCol, "' not found. Candidates: ",
             paste(grep("type|annot|label|ident|clust", colnames(md),
                        ignore.case = TRUE, value = TRUE), collapse = ", "),
             call. = FALSE)
    lab <- md[[labelCol]]
    nc  <- md[["nCount_RNA"]]

    lays <- tryCatch(SeuratObject::Layers(x[[assay]]),
                     error = function(e) character())
    .say(verbose, "%s layers: %s", assay, paste(lays, collapse = ", "))
    m <- NULL; how <- NA_character_

    if ("counts" %in% lays) {
        cand <- SeuratObject::GetAssayData(x, assay = assay, layer = "counts")
        if (length(cand) && length(cand@x)) {
            .say(verbose, "using counts layer (%.1f%% integer, max %.0f)",
                 100 * mean(abs(cand@x %% 1) < 1e-6), max(cand@x))
            m <- cand; how <- "counts layer, used directly"
        } else {
            .say(verbose, "counts layer present but empty; falling back to data")
        }
    }
    if (is.null(m)) {
        d <- SeuratObject::GetAssayData(x, assay = assay, layer = "data")
        mx <- max(d@x); mn <- min(d@x)
        fi <- mean(abs(d@x %% 1) < 1e-6)
        .say(verbose, "data layer: range %.3f..%.3f, %.1f%% integer", mn, mx,
             100 * fi)
        if (mn < 0)
            stop("data layer has negative values (Pearson residuals?); not ",
                 "usable as counts", call. = FALSE)
        if (mx > log_max) {
            .say(verbose, "data layer is COUNT-SCALE; using as-is")
            m <- d
            how <- sprintf("data layer on count scale (max %.1f), used as-is", mx)
        } else {
            if (is.null(nc))
                stop("data layer is log-normalised but nCount_RNA is absent; ",
                     "cannot invert", call. = FALSE)
            .say(verbose, "data layer is log-normalised (max %.2f); inverting", mx)
            ok <- !is.na(nc) & is.finite(nc) & nc > 0
            d <- d[, ok, drop = FALSE]; lab <- lab[ok]; nc <- nc[ok]
            dn <- dimnames(d)
            d <- expm1(d) %*% Matrix::Diagonal(x = nc / 1e4)
            dimnames(d) <- dn        # %*% Diagonal() drops dimnames
            m <- round(d)
            how <- "data layer log-normalised; expm1 * nCount_RNA/1e4, rounded"
        }
    }
    rm(x); gc()

    m <- .asDgC(m)
    fid <- if (!is.null(nc)) stats::median(Matrix::colSums(m) / nc) else NA_real_
    if (!is.na(fid) && (fid < 0.5 || fid > 1.5))
        stop("recovered counts do not match nCount_RNA (ratio ",
             signif(fid, 3), "); the layer was misclassified", call. = FALSE)

    cellTypeReference(m, lab, source = sprintf("Seurat object, assay %s", assay),
                      drop_types = drop_types,
                      notes = c(notes,
                                sprintf("labelCol=%s", labelCol),
                                sprintf("fidelity(colSums/nCount_RNA)=%s",
                                        if (is.na(fid)) "NA" else
                                            sprintf("%.3f", fid))),
                      derivation = how)
}

#' Per-type mean expression profiles, in a named orientation
#'
#' Returns each cell type's gene profile as a fraction of that type's total
#' counts. The orientation is an argument rather than a convention because
#' downstream consumers disagree: \pkg{SPLIT}'s
#' \code{rctd_free_purify} requires cell types in \emph{rows} and genes in
#' \emph{columns}, which is the transpose of what its documentation shows,
#' and supplying the documented orientation fails with a cell-type
#' mismatch rather than a dimension error.
#'
#' @param ref a reference from \code{\link{cellTypeReference}}.
#' @param genes genes to restrict to, in the order wanted. Defaults to all.
#' @param orientation \code{"types_x_genes"} (what SPLIT needs) or
#'   \code{"genes_x_types"}.
#' @return A numeric matrix in the requested orientation, rows summing to 1
#'   when \code{orientation = "types_x_genes"}.
#' @export
referenceMeans <- function(ref, genes = NULL,
                           orientation = c("types_x_genes", "genes_x_types")) {
    .assertReference(ref)
    orientation <- match.arg(orientation)
    m <- SummarizedExperiment::assay(ref, "counts")
    if (is.null(genes)) genes <- rownames(m)
    miss <- setdiff(genes, rownames(m))
    if (length(miss))
        stop(length(miss), " requested genes absent from the reference (e.g. ",
             paste(utils::head(miss, 3), collapse = ", "), ")", call. = FALSE)
    lab <- SummarizedExperiment::colData(ref)[[.labelCol(ref)]]
    types <- levels(factor(lab))

    out <- matrix(NA_real_, nrow = length(genes), ncol = length(types),
                  dimnames = list(genes, types))
    for (k in seq_along(types)) {
        sub <- m[genes, lab == types[k], drop = FALSE]
        tot <- sum(sub)
        out[, k] <- if (tot > 0) Matrix::rowSums(sub) / tot else 0
    }
    if (orientation == "types_x_genes") t(out) else out
}

#' Check a reference against a panel before committing to a long fit
#'
#' Reproduces the filtering that \code{createRctd} will apply, and reports
#' what each candidate per-cell depth threshold costs, per cell type.
#'
#' This exists because the failure it catches is expensive and arrives
#' late. A reference restricted to a targeted panel has per-cell totals one
#' to two orders of magnitude smaller than its whole-transcriptome totals,
#' so a depth threshold chosen for the latter removes most of the reference
#' when applied to the former -- and the resulting "need a minimum of N
#' cells for each cell type" error surfaces only when the first tile is
#' fitted, which can be twenty minutes into a run.
#'
#' @param ref a reference from \code{\link{cellTypeReference}}.
#' @param panel genes measured by the experiment, typically
#'   \code{rownames(x)}.
#' @param rctd parameters from \code{\link{rctdParams}}; its
#'   \code{ref_UMI_min} and \code{ref_n_cells_min} are the ones checked.
#' @param thresholds depth thresholds to tabulate for comparison.
#' @param hard_floor cells per type below which \code{createRctd} refuses
#'   outright, independently of \code{ref_n_cells_min}. Observed to be 12;
#'   it is a parameter because it is not documented and may vary.
#' @param error stop when the configured threshold fails, rather than only
#'   warning.
#' @return Invisibly, a \code{DataFrame} with one row per threshold:
#'   cells surviving, types surviving, and the smallest type.
#' @export
validateReference <- function(ref, panel, rctd = rctdParams(),
                              thresholds = c(0, 10, 25, 50, 100),
                              hard_floor = 12L, error = TRUE) {
    .assertReference(ref)
    m <- SummarizedExperiment::assay(ref, "counts")
    lab <- factor(SummarizedExperiment::colData(ref)[[.labelCol(ref)]])
    shared <- intersect(rownames(m), panel)
    if (!length(shared))
        stop("reference and panel share no genes; are both using the same ",
             "symbol namespace?", call. = FALSE)

    sub <- m[shared, , drop = FALSE]
    dep <- Matrix::colSums(sub)
    thr <- sort(unique(c(thresholds, rctd$ref_UMI_min)))

    n   <- length(thr)
    cells <- integer(n); ntypes <- integer(n)
    smallest <- character(n); small_n <- integer(n)
    for (i in seq_len(n)) {
        keep <- dep >= thr[i]
        tb <- table(droplevels(lab[keep]))
        cells[i] <- sum(keep)
        ntypes[i] <- length(tb)
        if (length(tb)) {
            smallest[i] <- names(tb)[which.min(tb)]
            small_n[i] <- min(tb)
        } else {
            smallest[i] <- NA_character_; small_n[i] <- 0L
        }
    }
    res <- S4Vectors::DataFrame(
        ref_UMI_min = thr, cells = cells, types = ntypes,
        smallest_type = smallest, smallest_n = small_n,
        configured = thr == rctd$ref_UMI_min)

    i <- which(res$configured)[1]
    floor_eff <- max(hard_floor, rctd$ref_n_cells_min)
    fail <- character(0)
    if (res$types[i] < nlevels(lab))
        fail[length(fail) + 1L] <- sprintf(
            "loses %d of %d cell types", nlevels(lab) - res$types[i],
            nlevels(lab))
    if (res$smallest_n[i] < floor_eff)
        fail[length(fail) + 1L] <- sprintf(
            "leaves only %d %s cells against a floor of %d",
            res$smallest_n[i], res$smallest_type[i], floor_eff)
    if (length(fail)) {
        txt <- sprintf(paste0(
            "ref_UMI_min=%g %s. The panel-gene depth here is median %.0f, ",
            "q10 %.0f, which is far below whole-transcriptome depth: pick ",
            "ref_UMI_min from the table above, not from a default tuned for ",
            "unrestricted references."),
            thr[i], paste(fail, collapse = " and "),
            stats::median(dep), stats::quantile(dep, 0.1))
        print(res)
        if (error) stop(txt, call. = FALSE) else warning(txt, call. = FALSE)
        return(invisible(res))
    }
    print(res)
    invisible(res)
}
