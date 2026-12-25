## ---------------------------------------------------------------------
## Cell-level QC: what the panel can support, what the fit produced, and
## what purification did to each gene.
## ---------------------------------------------------------------------

#' What the panel can and cannot distinguish in a reference
#'
#' For each reference cell type, reports how much of its identity survives
#' restriction to the measured panel: how many panel genes it expresses at
#' all, how many are specific to it, and how its panel-restricted depth
#' compares with its whole-reference depth.
#'
#' Run this before fitting. A cell type the panel barely covers will still
#' be called -- deconvolution assigns every cell to something -- but its
#' calls carry little information, and the fit gives no warning. Types that
#' rank lowest here are the ones whose downstream abundances should not be
#' interpreted.
#'
#' @param reference a reference from \code{\link{cellTypeReference}}.
#' @param panel genes measured by the experiment.
#' @param specificity_fold a gene counts as specific to a type when its
#'   mean fraction in that type exceeds this multiple of its mean fraction
#'   across the other types.
#' @param detect_frac a gene counts as expressed in a type when detected in
#'   at least this fraction of the type's cells.
#' @return A \code{DataFrame} with one row per cell type, ordered by number
#'   of specific genes ascending, so the least supported types are first.
#'   \code{metadata()} records the panel overlap and the genes absent from
#'   the reference.
#' @examples
#' set.seed(1)
#' prof <- matrix(0.5, 30, 3, dimnames = list(paste0("g", 1:30), c("A", "B", "C")))
#' prof[1:10, "A"] <- 8; prof[11:20, "B"] <- 8; prof[21:30, "C"] <- 8
#' lab <- rep(c("A", "B", "C"), each = 30)
#' m <- matrix(rpois(30 * 90, prof[, lab]), 30,
#'             dimnames = list(rownames(prof), paste0("c", 1:90)))
#' ref <- cellTypeReference(m, lab, source = "toy")
#' ## the panel measures all markers of A and B, two of C's
#' a <- auditPanelCoverage(ref, panel = paste0("g", 1:22))
#' a                                       # C, the least supported, first
#' S4Vectors::metadata(a)$shared
#' @export
auditPanelCoverage <- function(reference, panel, specificity_fold = 3,
                               detect_frac = 0.1) {
    .assertReference(reference)
    m <- SummarizedExperiment::assay(reference, "counts")
    lab <- factor(SummarizedExperiment::colData(reference)[[.labelCol(reference)]])
    shared <- intersect(rownames(m), panel)
    if (!length(shared))
        stop("reference and panel share no genes", call. = FALSE)

    sub <- m[shared, , drop = FALSE]
    types <- levels(lab)
    nt <- length(types)
    prof <- referenceMeans(reference, genes = shared,
                           orientation = "genes_x_types")

    n_expr <- integer(nt); n_spec <- integer(nt)
    dep_panel <- numeric(nt); dep_full <- numeric(nt); n_cells <- integer(nt)
    for (k in seq_len(nt)) {
        ix <- lab == types[k]
        n_cells[k] <- sum(ix)
        s <- sub[, ix, drop = FALSE]
        n_expr[k] <- sum(Matrix::rowSums(s > 0) >= detect_frac * ncol(s))
        other <- prof[, setdiff(types, types[k]), drop = FALSE]
        om <- if (ncol(other)) rowMeans(other) else 0
        n_spec[k] <- sum(prof[, k] > specificity_fold * om & prof[, k] > 0)
        dep_panel[k] <- stats::median(Matrix::colSums(s))
        dep_full[k] <- stats::median(Matrix::colSums(m[, ix, drop = FALSE]))
    }

    out <- S4Vectors::DataFrame(
        cell_type = types, cells = n_cells,
        genes_expressed = n_expr, genes_specific = n_spec,
        panel_depth = dep_panel, full_depth = dep_full,
        depth_ratio = dep_panel / dep_full)
    out <- out[order(out$genes_specific), ]
    S4Vectors::metadata(out) <- list(
        panel_size = length(panel), shared = length(shared),
        absent_from_reference = setdiff(panel, rownames(m)),
        specificity_fold = specificity_fold, detect_frac = detect_frac)
    out
}

#' Composition and marker concordance of a fitted section
#'
#' @param x output of \code{\link{rctdSplitTiled}}.
#' @param markers named list or character vector of genes expected to mark
#'   particular called types. When a named list (\code{list(B.Cells =
#'   "MS4A1")}), concordance is checked against the named expectation; when
#'   unnamed, the dominant type is simply reported.
#' @param by optional grouping of cells, length \code{ncol(x)}, for a
#'   composition breakdown -- a spatial partition, a tile, an annotated
#'   region.
#' @param assay assay to take marker counts from; by default \code{"counts"},
#'   or \code{"X"} as in a table read from a SpatialData store.
#' @return A \code{DataFrame} of marker concordance: dominant called type,
#'   its share of the marker's counts, and the fold over the runner-up.
#'   \code{metadata()} carries \code{composition}, \code{spot_class} counts
#'   and, when \code{by} is given, the per-group composition.
#' @examples
#' ## a small fit shipped with the package: 3 simulated types, 300 cells;
#' ## inst/scripts/make-toy-fit.R made it with rctdSplitTiled()
#' toy <- readRDS(system.file("extdata", "toy", "toy_fit.rds",
#'                            package = "spatialDataJourneys"))
#' fit <- toy$section
#' ## in the simulation g1-g20 mark A, g21-g40 B and g41-g60 C
#' side <- ifelse(SingleCellExperiment::reducedDim(fit, "spatial")[, 1] < 50,
#'                "left", "right")
#' q <- cellTypeQC(fit, markers = list(A = c("g1", "g2"), B = "g21", C = "g41"),
#'                 by = side)
#' q
#' S4Vectors::metadata(q)$composition
#' S4Vectors::metadata(q)$by_group
#' @export
cellTypeQC <- function(x, markers = NULL, by = NULL, assay = NULL) {
    .assertRctdSplit(x)
    if (is.null(assay)) assay <- .countsName(x)
    cd <- SummarizedExperiment::colData(x)
    ft <- factor(cd$first_type)
    comp <- sort(table(ft), decreasing = TRUE)

    res <- NULL
    if (length(markers)) {
        gset <- if (is.list(markers)) unlist(markers, use.names = FALSE) else
            as.character(markers)
        expect <- if (is.list(markers))
            rep(names(markers), lengths(markers)) else rep(NA_character_,
                                                           length(gset))
        m <- SummarizedExperiment::assay(x, assay)
        have <- gset %in% rownames(m)
        gset <- gset[have]; expect <- expect[have]
        ng <- length(gset)
        dom <- character(ng); share <- numeric(ng); fold <- numeric(ng)
        for (k in seq_len(ng)) {
            tot <- tapply(m[gset[k], ], ft, sum)
            tot <- sort(tot[!is.na(tot)], decreasing = TRUE)
            dom[k] <- names(tot)[1]
            share[k] <- tot[1] / sum(tot)
            fold[k] <- if (length(tot) > 1) tot[1] / tot[2] else Inf
        }
        res <- S4Vectors::DataFrame(
            marker = gset, expected_type = expect, dominant_type = dom,
            share = share, fold_over_runner_up = fold,
            concordant = is.na(expect) | dom == expect)
    }
    if (is.null(res))
        res <- S4Vectors::DataFrame(marker = character(0))

    bycomp <- NULL
    if (!is.null(by)) {
        if (length(by) != ncol(x))
            stop("'by' must have length ncol(x)", call. = FALSE)
        bycomp <- prop.table(table(group = by, type = ft), margin = 1)
    }
    S4Vectors::metadata(res) <- list(
        composition = comp,
        composition_frac = round(prop.table(comp), 4),
        spot_class = table(cd$spot_class),
        split_applied = sum(cd$split_applied),
        by_group = bycomp)
    res
}

#' What purification did to each gene
#'
#' Separates two outcomes that an overall removal fraction conflates:
#' counts removed from cells where a gene does not belong, which is
#' purification working, and counts removed from cells where it does, which
#' is a gene being destroyed.
#'
#' In practice genes divide sharply rather than continuously. A gene is
#' either preserved essentially exactly within its own cell type while its
#' contamination elsewhere goes to zero, or it is removed everywhere --
#' which happens when a gene is never majority-weight in any cell type,
#' the signature of a probe whose signal does not belong to the cells
#' carrying it. The \code{retained_in_own_type} column is what distinguishes
#' them, and a bimodal distribution of that column is the expected result.
#'
#' @param x output of \code{\link{rctdSplitTiled}}, with a \code{purified}
#'   assay.
#' @param reference the reference used for the fit; its per-type profiles
#'   determine which type each gene belongs to.
#' @param genes genes to audit; defaults to all shared genes.
#' @param min_cells skip a gene whose assigned type has fewer cells.
#' @return A \code{DataFrame} with one row per gene: \code{own_type}, total
#'   raw and purified counts, overall removed fraction,
#'   \code{retained_in_own_type}, and the worst contaminated other type
#'   before and after. \code{metadata()} carries the overall retention and
#'   a tabulation of \code{retained_in_own_type}.
#' @examples
#' ## a small fit shipped with the package: 3 simulated types, 300 cells;
#' ## inst/scripts/make-toy-fit.R made it with rctdSplitTiled()
#' toy <- readRDS(system.file("extdata", "toy", "toy_fit.rds",
#'                            package = "spatialDataJourneys"))
#' a <- purificationAudit(toy$section, toy$reference, min_cells = 20)
#' head(a)
#' S4Vectors::metadata(a)[c("cells_purified", "overall_retention",
#'                          "retained_in_own_type_bins")]
#' @export
purificationAudit <- function(x, reference, genes = NULL, min_cells = 50L) {
    .assertRctdSplit(x, need_purified = TRUE)
    .assertReference(reference)
    cd <- SummarizedExperiment::colData(x)
    use <- cd$split_applied
    if (!any(use))
        stop("no cells were purified", call. = FALSE)

    raw <- SummarizedExperiment::assay(x, .countsName(x))[, use, drop = FALSE]
    pur <- SummarizedExperiment::assay(x, "purified")[, use, drop = FALSE]
    ft <- factor(as.character(cd$first_type[use]))
    if (is.null(genes)) genes <- rownames(raw)
    genes <- intersect(genes, rownames(raw))

    prof <- referenceMeans(reference, genes = genes,
                           orientation = "genes_x_types")
    types <- intersect(colnames(prof), levels(ft))
    prof <- prof[, types, drop = FALSE]
    own <- types[apply(prof, 1, which.max)]
    names(own) <- genes

    ok_types <- names(which(table(ft) >= min_cells))
    ng <- length(genes)

    ## Per-type totals come from one sparse product rather than a loop of
    ## row extractions: pulling a single row out of a column-compressed
    ## matrix costs a scan of all its non-zeros, so a per-gene loop is
    ## O(genes x nnz) where this is O(nnz).
    ind <- Matrix::sparseMatrix(
        i = seq_along(ft), j = as.integer(ft), x = 1,
        dims = c(length(ft), nlevels(ft)),
        dimnames = list(NULL, levels(ft)))
    raw_by <- as.matrix(raw[genes, , drop = FALSE] %*% ind)
    pur_by <- as.matrix(pur[genes, , drop = FALSE] %*% ind)
    n_by <- Matrix::colSums(ind)

    raw_tot <- rowSums(raw_by); pur_tot <- rowSums(pur_by)
    keep_own <- rep(NA_real_, ng)
    worst_type <- rep(NA_character_, ng)
    worst_raw <- rep(NA_real_, ng); worst_pur <- rep(NA_real_, ng)

    for (k in seq_len(ng)) {
        o <- own[genes[k]]
        if (o %in% ok_types && raw_by[k, o] > 0)
            keep_own[k] <- pur_by[k, o] / raw_by[k, o]
        others <- setdiff(ok_types, o)
        if (length(others)) {
            mr <- raw_by[k, others] / n_by[others]
            w <- which.max(mr)
            worst_type[k] <- others[w]
            worst_raw[k] <- mr[w]
            worst_pur[k] <- pur_by[k, others[w]] / n_by[others[w]]
        }
    }

    out <- S4Vectors::DataFrame(
        gene = genes, own_type = unname(own[genes]),
        raw_total = raw_tot, purified_total = pur_tot,
        frac_removed = 1 - pur_tot / raw_tot,
        retained_in_own_type = keep_own,
        worst_other_type = worst_type,
        worst_other_raw_mean = worst_raw,
        worst_other_purified_mean = worst_pur)
    out <- out[order(out$retained_in_own_type), ]

    S4Vectors::metadata(out) <- list(
        cells_purified = sum(use),
        overall_retention = sum(pur_tot) / sum(raw_tot),
        retained_in_own_type_bins = table(cut(
            keep_own, c(-Inf, 0.01, 0.5, 0.9, 0.99, Inf),
            labels = c("destroyed", "mostly lost", "reduced",
                       "near-exact", "exact"))),
        destroyed = genes[!is.na(keep_own) & keep_own < 0.01])
    out
}
