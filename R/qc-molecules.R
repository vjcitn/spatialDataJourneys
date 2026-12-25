## ---------------------------------------------------------------------
## Molecule-level QC. Independent of segmentation and of cell typing,
## which is exactly why it should be run first: it can disqualify a gene
## before any cell-level conclusion is drawn from it.
## ---------------------------------------------------------------------

#' Per-feature quality from the transcript table
#'
#' Summarises each panel feature by abundance, how often its molecules fall
#' inside a nucleus, how far they sit from the nearest nucleus, and how
#' often they were assigned to a cell at all. Control features are profiled
#' alongside the genes to give the background its own measured scale rather
#' than an assumed one.
#'
#' \strong{Why localisation matters.} Mean distance to the nearest nucleus
#' separates two things that cell-level analysis cannot. A gene whose
#' molecules decode correctly but sit far from nuclei is a gene whose
#' counts are distributed into whatever segmentation mask claims the
#' territory, so apparent enrichment of that gene in a cell population may
#' be ambient pick-up rather than expression. Running this before any
#' marker-based reasoning is cheaper than discovering it afterwards; see
#' \code{\link{ambientGradedEnrichment}} for the corresponding test.
#'
#' \strong{Why controls agreeing is good news.} When the negative control
#' classes -- probe, codeword and unassigned-codeword -- have similar
#' per-feature counts, background is decoding noise distributed evenly
#' across codewords. When the probe class runs much higher, background is
#' non-specific binding to tissue, which is a different and worse problem.
#'
#' @param points the transcript table: an \pkg{arrow} Dataset, a path to a
#'   Parquet file or directory, or a data frame. The columns used are
#'   \code{feature_name}, \code{qv}, \code{cell_id},
#'   \code{overlaps_nucleus} and \code{nucleus_distance}.
#' @param qv_min Phred-scale decoding quality floor; 20 is the
#'   platform-recommended cut.
#' @param unassigned the sentinel value \code{cell_id} takes for a molecule
#'   not assigned to any cell.
#' @param control_pattern regular expression identifying control features.
#'   Applied in R after aggregation, never pushed down: \code{feature_name}
#'   is dictionary-encoded, and \pkg{arrow} has no regex kernel for
#'   dictionary columns, so a pushed-down \code{grepl} fails outright.
#' @param nd_quantile quantile of gene mean-nucleus-distance above which a
#'   gene is flagged as poorly localised.
#' @return A \code{DataFrame}, one row per feature, with \code{n},
#'   \code{in_nuc}, \code{mean_nd}, \code{assign_rate}, \code{is_control},
#'   \code{class} and \code{flags}. \code{metadata()} carries the
#'   per-control-class summary and the thresholds used.
#' @examples
#' if (requireNamespace("dplyr", quietly = TRUE)) {
#'     set.seed(1)
#'     ## a toy transcript table: 20 genes, GENE20 farthest from nuclei,
#'     ## GENE1 at background level, and three negative controls
#'     feats <- c(paste0("GENE", 1:20), "NegControlProbe_1",
#'                "NegControlProbe_2", "NegControlCodeword_1")
#'     n <- c(20, rep(500, 19), 20, 25, 18)
#'     nd <- c(seq(1, 10, length.out = 20), 15, 15, 15)
#'     f <- rep(feats, n)
#'     tx <- data.frame(
#'         feature_name = f,
#'         qv = sample(c(10, 30, 40), length(f), replace = TRUE,
#'                     prob = c(0.1, 0.45, 0.45)),
#'         cell_id = ifelse(runif(length(f)) < 0.9, "cell_1", "UNASSIGNED"),
#'         overlaps_nucleus = rbinom(length(f), 1, 0.5),
#'         nucleus_distance = rexp(length(f), 1 / rep(nd, n)))
#'     q <- panelQC(tx)
#'     print(head(q))
#'     print(q[nzchar(q$flags), c("feature", "n", "mean_nd", "flags")])
#'     print(S4Vectors::metadata(q)$control_classes)
#' }
#' @export
panelQC <- function(points, qv_min = 20, unassigned = "UNASSIGNED",
                    control_pattern =
                        "^(NegControl|Unassigned|BLANK|antisense)",
                    nd_quantile = 0.9) {
    .needPkg("dplyr", "aggregate the transcript table")
    if (is.character(points) && length(points) == 1L) {
        .needPkg("arrow", "read a Parquet transcript table")
        points <- arrow::open_dataset(points)
    }

    agg <- dplyr::collect(
        dplyr::summarise(
            dplyr::group_by(
                dplyr::filter(points, qv >= qv_min),
                feature_name),
            n = dplyr::n(),
            in_nuc = mean(overlaps_nucleus == 1),
            mean_nd = mean(nucleus_distance)))

    ## Assignment rate needs a second pass rather than a grouped logical,
    ## because equality against the sentinel is the only predicate that
    ## reliably pushes down onto a dictionary-encoded column.
    una <- dplyr::collect(
        dplyr::summarise(
            dplyr::group_by(
                dplyr::filter(points, qv >= qv_min,
                              cell_id == unassigned),
                feature_name),
            n_unassigned = dplyr::n()))

    agg <- merge(as.data.frame(agg), as.data.frame(una),
                 by = "feature_name", all.x = TRUE)
    agg$n_unassigned[is.na(agg$n_unassigned)] <- 0L
    agg$assign_rate <- 1 - agg$n_unassigned / agg$n
    feat <- as.character(agg$feature_name)

    is_ctl <- grepl(control_pattern, feat)
    cls <- ifelse(is_ctl, sub("^(NegControlProbe|NegControlCodeword|UnassignedCodeword|BLANK|antisense).*",
                              "\\1", feat), "gene")
    cls[is_ctl & cls == feat] <- "control_other"

    gene <- !is_ctl
    ctl_q95 <- if (any(is_ctl)) stats::quantile(agg$n[is_ctl], 0.95) else NA_real_
    nd_cut <- if (any(gene)) stats::quantile(agg$mean_nd[gene], nd_quantile,
                                            na.rm = TRUE) else NA_real_

    flags <- character(nrow(agg))
    add <- function(f, cond, lab) {
        f[cond] <- ifelse(nzchar(f[cond]), paste(f[cond], lab, sep = ","), lab)
        f
    }
    if (!is.na(ctl_q95))
        flags <- add(flags, gene & agg$n <= ctl_q95, "background_level")
    if (!is.na(nd_cut))
        flags <- add(flags, gene & agg$mean_nd > nd_cut, "poorly_localized")

    out <- S4Vectors::DataFrame(
        feature = feat, n = agg$n, in_nuc = agg$in_nuc,
        mean_nd = agg$mean_nd, assign_rate = agg$assign_rate,
        is_control = is_ctl, class = cls, flags = flags)
    out <- out[order(-out$n), ]

    ctl_summary <- NULL
    if (any(is_ctl)) {
        med <- tapply(agg$n[is_ctl], cls[is_ctl], stats::median)
        cnt <- table(cls[is_ctl])
        nms <- names(med)
        ctl_summary <- S4Vectors::DataFrame(
            class = nms, features = as.integer(cnt[nms]),
            median_n = as.numeric(med[nms]))
    }

    S4Vectors::metadata(out) <- list(
        qv_min = qv_min, control_q95 = ctl_q95, nd_cut = nd_cut,
        control_classes = ctl_summary,
        n_genes_at_background = sum(gene & !is.na(ctl_q95) & agg$n <= ctl_q95))
    out
}

#' Is an apparent enrichment explained by poor gene localisation?
#'
#' Given a cell subset that looks enriched for something, tests whether its
#' apparent enrichment across all genes tracks how badly each gene
#' localises to nuclei. A strong positive association means the subset
#' consists of masks that over-capture ambient material, and that its
#' "markers" are simply the panel's leakiest genes rather than evidence of
#' a cell population.
#'
#' Enrichment is computed per gene as counts per total counts, which
#' removes sequencing-depth differences exactly rather than approximately:
#' comparing per-cell means instead will report a depth gradient as
#' biology.
#'
#' @param x output of \code{\link{rctdSplitTiled}}, or any
#'   \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment} with the assay named below.
#' @param cells the suspect subset: a logical vector over
#'   \code{colnames(x)}, or cell identifiers.
#' @param localization output of \code{\link{panelQC}}, or any data frame
#'   with \code{feature} and \code{mean_nd} columns.
#' @param reference_cells the comparison set; defaults to the complement of
#'   \code{cells}. Restrict it to the same region or the same called cell
#'   type when the subset is spatially or compositionally skewed, so that
#'   the comparison is not confounded by what you already know differs.
#' @param assay assay to use; by default \code{"counts"}, or \code{"X"} as
#'   in a table read from a SpatialData store.
#' @param min_n drop genes with fewer than this many molecules in
#'   \code{localization}, where the localisation estimate is itself noisy.
#' @param method correlation method.
#' @return A \code{DataFrame}, one row per gene, with \code{enrichment},
#'   \code{log2_enrichment} and \code{mean_nd}. \code{metadata()} carries
#'   \code{rho}, the association being tested, and the group sizes.
#' @examples
#' set.seed(1)
#' ng <- 30; nc <- 200
#' genes <- paste0("g", 1:ng)
#' nd <- seq(1, 30, length.out = ng)       # mean distance to nucleus per gene
#' m <- matrix(rpois(ng * nc, 5), ng, dimnames = list(genes, paste0("c", 1:nc)))
#' ## 40 masks that pick up ambient counts, more of the poorly localised genes
#' suspect <- seq_len(nc) <= 40
#' m[, suspect] <- m[, suspect] + rpois(ng * 40, rep(nd / 5, 40))
#' x <- SummarizedExperiment::SummarizedExperiment(list(counts = m))
#' e <- ambientGradedEnrichment(x, suspect,
#'                              localization = data.frame(feature = genes,
#'                                                        mean_nd = nd))
#' S4Vectors::metadata(e)[c("rho", "interpretation")]
#' head(e)
#' @export
ambientGradedEnrichment <- function(x, cells, localization,
                                    reference_cells = NULL,
                                    assay = NULL, min_n = 5000,
                                    method = c("spearman", "pearson")) {
    method <- match.arg(method)
    if (is.null(assay)) assay <- .countsName(x)
    m <- SummarizedExperiment::assay(x, assay)
    if (is.logical(cells)) {
        if (length(cells) != ncol(m))
            stop("logical 'cells' must have length ncol(x)", call. = FALSE)
        a <- cells
    } else {
        a <- colnames(m) %in% cells
    }
    if (is.null(reference_cells)) {
        b <- !a
    } else if (is.logical(reference_cells)) {
        b <- reference_cells
    } else {
        b <- colnames(m) %in% reference_cells
    }
    b <- b & !a
    if (!any(a) || !any(b))
        stop("one of the two groups is empty", call. = FALSE)

    dep <- Matrix::colSums(m)
    ta <- sum(dep[a]); tb <- sum(dep[b])
    ea <- Matrix::rowSums(m[, a, drop = FALSE]) / ta
    eb <- Matrix::rowSums(m[, b, drop = FALSE]) / tb
    enr <- ea / eb

    loc <- as.data.frame(localization)
    if (!all(c("feature", "mean_nd") %in% colnames(loc)))
        stop("localization needs 'feature' and 'mean_nd' columns; pass ",
             "panelQC() output", call. = FALSE)
    if ("n" %in% colnames(loc)) loc <- loc[loc$n >= min_n, , drop = FALSE]
    if ("is_control" %in% colnames(loc))
        loc <- loc[!loc$is_control, , drop = FALSE]

    keep <- intersect(names(enr), loc$feature)
    loc <- loc[match(keep, loc$feature), , drop = FALSE]
    e <- enr[keep]
    ok <- is.finite(e) & e > 0 & is.finite(loc$mean_nd)
    if (sum(ok) < 10L)
        stop("only ", sum(ok), " usable genes; lower min_n or widen the ",
             "comparison group", call. = FALSE)

    rho <- stats::cor(log2(e[ok]), loc$mean_nd[ok], method = method)
    out <- S4Vectors::DataFrame(
        feature = keep[ok], enrichment = e[ok],
        log2_enrichment = log2(e[ok]), mean_nd = loc$mean_nd[ok],
        n_molecules = if ("n" %in% colnames(loc)) loc$n[ok] else NA_integer_)
    out <- out[order(-out$log2_enrichment), ]
    S4Vectors::metadata(out) <- list(
        rho = rho, method = method, n_genes = sum(ok),
        n_cells = sum(a), n_reference_cells = sum(b),
        interpretation = if (rho > 0.4)
            "enrichment tracks gene localisation: consistent with ambient pick-up, not cell identity"
        else if (rho < 0.15)
            "enrichment does not track localisation: not explained by ambient pick-up"
        else "equivocal")
    out
}
