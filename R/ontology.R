## Cell Ontology (CL) context for a reference's cell types.
##
## Demonstration functions for inst/ADRs/cell-ontology-context.md. Nothing
## here changes an object, so nothing calls .step().
##
## Two sources:
## - the marker table shipped in inst/extdata/ontology/cl_markers.rds,
##   built by inst/scripts/ontology/build_cl_markers.R from pr.db, cl.db,
##   org.Hs.eg.db and ComplexPortal (Decisions 4 and 11). It holds each
##   marker relation as asserted on its CL term;
## - cl.db itself, queried live for the hierarchy and for GO and UBERON
##   relations.

.CL_POS <- c("RO:0002104", "RO:0002292", "RO:0015015", "BFO:0000051", "CL:4030045")
.CL_NEG <- c("CL:4030046", "RO:0015016")

.ontoEnv <- new.env(parent = emptyenv())

## The shipped marker table, read once per session.
.clMarkerTable <- function() {
    if (is.null(.ontoEnv$markers)) {
        f <- system.file("extdata", "ontology", "cl_markers.rds",
                         package = "spatialDataJourneys")
        if (!nzchar(f)) stop("cl_markers.rds is missing from the installed package")
        .ontoEnv$markers <- readRDS(f)
    }
    .ontoEnv$markers
}

## A read-only DBI connection to cl.db. `cl_db` is NULL (obtain cl.db
## through ontoProc2::semsql_connect(), which downloads it on first use),
## the path to a semantic SQL cl.db, or an open DBI connection. Returns
## list(con, own): `own` says whether the caller must disconnect.
.clConnect <- function(cl_db = NULL) {
    .needPkg("DBI", "query the Cell Ontology")
    if (inherits(cl_db, "DBIConnection")) return(list(con = cl_db, own = FALSE))
    .needPkg("RSQLite", "query the Cell Ontology")
    if (is.null(cl_db)) cl_db <- .clObtain()
    if (!is.character(cl_db) || length(cl_db) != 1L || !file.exists(cl_db))
        stop("'cl_db' must be NULL, an open DBI connection or the path to a cl.db file")
    con <- DBI::dbConnect(RSQLite::SQLite(), cl_db, flags = RSQLite::SQLITE_RO)
    .clCheckRelease(con)
    .clFixtureNote(con, cl_db)
    list(con = con, own = TRUE)
}

#' A small subset of cl.db shipped for tests, examples and CI
#'
#' The full semantic SQL \code{cl.db} is about 550 MB, and
#' \code{ontoProc2::semsql_connect()} downloads it on first use. This
#' package ships a subset of 0.6 MB: the Wu minor anchors and the CL terms
#' its tests, examples and vignette use, with all their ancestors and their
#' descendants to distance 2, under the same table names, so every function
#' that takes \code{cl_db} accepts it. Within that set it answers as the
#' full \code{cl.db} of the same release does; for other terms its results
#' are incomplete, and the functions say so with a message the first time
#' it is used in a session.
#'
#' It is built by \code{inst/scripts/ontology/build_cl_fixture.R} from the
#' release the shipped marker table was built from.
#'
#' @return The path to the subset, an SQLite file.
#' @examples
#' f <- clFixture()
#' file.size(f)
#' if (requireNamespace("RSQLite", quietly = TRUE)) {
#'     print(clAncestors("CL:0000625", cl_db = f))
#' }
#' @export
clFixture <- function() {
    f <- system.file("extdata", "ontology", "cl_fixture.db",
                     package = "spatialDataJourneys")
    if (!nzchar(f)) stop("cl_fixture.db is missing from the installed package")
    f
}

## Path to the full cl.db through ontoProc2, which downloads it (~550 MB)
## on first use. Fails with a message that says what to do instead.
.clObtain <- function() {
    .needPkg("ontoProc2", "obtain the Cell Ontology database")
    sc <- tryCatch(suppressMessages(ontoProc2::semsql_connect(ontology = "cl")),
                   error = function(e) stop(
        "could not obtain cl.db through ontoProc2::semsql_connect(): ",
        conditionMessage(e), "\nPass cl_db = the path to a semantic SQL cl.db, ",
        "or, for demonstration only, the subset shipped with this package: ",
        "clFixture()", call. = FALSE))
    on.exit(suppressMessages(ontoProc2::disconnect(sc)))
    sc@db_path
}

## A fixture built by inst/scripts/ontology/build_cl_fixture.R carries a
## marker row. Say so once per file and session, so a subset's results are
## never taken for the full ontology.
.clFixtureNote <- function(con, path) {
    key <- paste0("fixture:", normalizePath(path))
    if (isTRUE(.ontoEnv[[key]])) return(invisible())
    .ontoEnv[[key]] <- TRUE
    v <- DBI::dbGetQuery(con, "SELECT value FROM statements
                               WHERE subject = 'sdj:fixture'")$value
    if (length(v))
        message("Using a cl.db subset, not the full Cell Ontology: ", v[1],
                ". Results for other terms are incomplete.")
    invisible()
}

## Warn, once per session, when cl.db is not the release the marker table
## was built from.
.clCheckRelease <- function(con) {
    if (isTRUE(.ontoEnv$release_checked)) return(invisible())
    .ontoEnv$release_checked <- TRUE
    v <- DBI::dbGetQuery(con, "SELECT coalesce(value, object) AS v FROM statements
                               WHERE subject NOT LIKE '_:%'
                                 AND predicate IN ('owl:versionIRI', 'owl:versionInfo')")$v
    built <- .clMarkerTable()$releases[["cl"]]
    if (!identical(paste(unique(v), collapse = " "), built))
        warning("cl.db (", paste(unique(v), collapse = " "), ") is not the release the ",
                "shipped marker table was built from (", built, ")", call. = FALSE)
    invisible()
}

.withCl <- function(cl_db, f) {
    cc <- .clConnect(cl_db)
    if (cc$own) on.exit(DBI::dbDisconnect(cc$con))
    f(cc$con)
}

.sqlIn <- function(x) paste0("'", gsub("'", "''", unique(x), fixed = TRUE), "'", collapse = ",")

## Labels of terms, one per term (cl.db may hold duplicates).
.clLabels <- function(con, ids) {
    if (!length(ids)) return(character())
    l <- DBI::dbGetQuery(con, sprintf(
        "SELECT subject, value FROM rdfs_label_statement WHERE subject IN (%s)", .sqlIn(ids)))
    l <- l[!duplicated(l$subject), ]
    unname(stats::setNames(l$value, l$subject)[ids])
}

.assertCurie <- function(curie) {
    if (!is.character(curie) || length(curie) != 1L || !grepl("^CL:[0-9]{7}$", curie))
        stop("'curie' must be one Cell Ontology id, such as \"CL:0000625\"")
}

## Panel genes from a character vector or an object with rownames.
.panelGenes <- function(panel) {
    if (is.null(panel)) return(NULL)
    if (is.character(panel)) return(unique(panel))
    rn <- rownames(panel)
    if (is.null(rn)) stop("'panel' must be gene symbols or an object whose rownames are")
    unique(rn)
}

## CL subclass closure in one direction, with the shortest distance.
.clWalk <- function(con, curie, up, max_depth) {
    join <- if (up) "e.subject = w.id" else "e.object = w.id"
    nxt <- if (up) "e.object" else "e.subject"
    sql <- sprintf(
        "WITH RECURSIVE w(id, d) AS (
           SELECT ?, 0
           UNION
           SELECT %s, w.d + 1 FROM edge e JOIN w ON %s
           WHERE e.predicate = 'rdfs:subClassOf' AND %s LIKE 'CL:%%' AND w.d < ?)
         SELECT id AS curie, min(d) AS distance FROM w WHERE d > 0
         GROUP BY id ORDER BY distance, id", nxt, join, nxt)
    DBI::dbGetQuery(con, sql, params = list(curie, as.integer(max_depth)))
}

#' Cell Ontology ancestors and descendants of a term
#'
#' Walks the Cell Ontology (CL) subclass hierarchy from one term, using
#' CL's asserted \code{rdfs:subClassOf} edges between CL terms.
#'
#' @param curie One CL id, such as \code{"CL:0000625"}.
#' @param max_depth For descendants, the largest distance returned;
#'   \code{NULL} for all.
#' @param tissue Optional UBERON id, such as \code{"UBERON:0001911"}
#'   (mammary gland). Adds the column \code{in_tissue}.
#' @param cl_db \code{NULL} to obtain \code{cl.db} through
#'   \code{ontoProc2::semsql_connect(ontology = "cl")} (downloaded on first
#'   use and, by ontoProc2's default, refreshed when stale), the path to a
#'   semantic SQL \code{cl.db}, or an open DBI connection to one.
#'   \code{\link{clFixture}()} is a small subset shipped with the package.
#'
#' @return A \code{data.frame} with \code{curie}, \code{label} and
#'   \code{distance}, the number of subclass steps from \code{curie}
#'   (shortest path). For descendants, also \code{part_of}, the UBERON
#'   terms the descendant is asserted to be part of, and, when
#'   \code{tissue} is given, \code{in_tissue}: \code{TRUE} when the term is
#'   entailed to be part of \code{tissue}, \code{FALSE} when it is part of
#'   other anatomy only, \code{NA} when CL ties it to no anatomy beyond
#'   what \code{curie} itself is part of (most immune types: every T cell
#'   is part of "immune system"). Candidate refinements for a section are the
#'   descendants whose \code{in_tissue} is \code{TRUE} or \code{NA}.
#'
#' @examples
#' if (requireNamespace("ontoProc2", quietly = TRUE)) {
#'     ## CD8-positive, alpha-beta T cell, up to "cell"
#'     print(clAncestors("CL:0000625"))
#'     ## macrophage subtypes, flagged for the mammary gland
#'     d <- clDescendants("CL:0000235", max_depth = 1, tissue = "UBERON:0001911")
#'     print(d[, c("label", "part_of", "in_tissue")])
#' }
#' @export
clAncestors <- function(curie, cl_db = NULL) {
    .assertCurie(curie)
    .withCl(cl_db, function(con) {
        a <- .clWalk(con, curie, up = TRUE, max_depth = 1000L)
        data.frame(curie = a$curie, label = .clLabels(con, a$curie),
                   distance = a$distance)
    })
}

#' @rdname clAncestors
#' @export
clDescendants <- function(curie, max_depth = NULL, tissue = NULL, cl_db = NULL) {
    .assertCurie(curie)
    if (!is.null(tissue) && !(is.character(tissue) && length(tissue) == 1L &&
                              startsWith(tissue, "UBERON:")))
        stop("'tissue' must be NULL or one UBERON id")
    if (is.null(max_depth)) max_depth <- 1000L
    .withCl(cl_db, function(con) {
        d <- .clWalk(con, curie, up = FALSE, max_depth = max_depth)
        out <- data.frame(curie = d$curie, label = .clLabels(con, d$curie),
                          distance = d$distance)
        if (!nrow(out)) {
            out$part_of <- character()
            if (!is.null(tissue)) out$in_tissue <- logical()
            return(out)
        }
        po <- DBI::dbGetQuery(con, sprintf(
            "SELECT subject, object FROM edge WHERE predicate = 'BFO:0000050'
               AND object LIKE 'UBERON:%%' AND subject IN (%s)", .sqlIn(out$curie)))
        po$label <- .clLabels(con, po$object)
        out$part_of <- vapply(out$curie, function(k)
            paste(unique(po$label[po$subject == k]), collapse = "; "), "", USE.NAMES = FALSE)
        if (!is.null(tissue)) {
            ## Anatomy every descendant inherits from `curie` (e.g. "immune
            ## system" for T cells) says nothing about the section, so only
            ## anatomy beyond the anchor's own counts.
            ep <- DBI::dbGetQuery(con, sprintf(
                "SELECT subject, object FROM entailed_edge WHERE predicate = 'BFO:0000050'
                   AND object LIKE 'UBERON:%%' AND subject IN (%s)",
                .sqlIn(c(curie, out$curie))))
            own <- ep[!ep$object %in% ep$object[ep$subject == curie], ]
            inT <- unique(ep$subject[ep$object == tissue])
            out$in_tissue <- ifelse(out$curie %in% inT, TRUE,
                                    ifelse(out$curie %in% own$subject, FALSE, NA))
        }
        out
    })
}

#' Marker genes of a Cell Ontology term
#'
#' Positive and negative protein markers that the Cell Ontology (CL)
#' asserts for a term and, by default, for its CL ancestors, resolved to
#' human genes. Read from a table shipped with the package and built by
#' \code{inst/scripts/ontology/build_cl_markers.R}:
#' \itemize{
#'   \item \code{source = "PR"}: CL relations to Protein Ontology terms,
#'     resolved through PR's own cross-references to HGNC genes.
#'   \item \code{source = "ComplexPortal"} or \code{"GO"}: CL's positive
#'     relations to GO protein complexes, resolved to ComplexPortal's
#'     subunits where ComplexPortal has the complex, otherwise to genes
#'     annotated to the GO term (org.Hs.eg.db, IEA and ND evidence
#'     excluded). Among the complexes collected for a term, one that is a
#'     GO ancestor of another is dropped, so that, for example, "MHC class
#'     II protein complex" is not widened to "MHC protein complex".
#' }
#' The releases used are in \code{attr(result, "releases")}.
#'
#' @param curie One CL id.
#' @param panel Optional gene symbols, or an object whose rownames are
#'   gene symbols (a section, a reference). Adds the column
#'   \code{on_panel}.
#' @param inherit Include markers asserted on CL ancestors.
#' @inheritParams clAncestors
#'
#' @return A \code{data.frame}, one row per relation and gene:
#'   \code{symbol}, \code{direction} (\code{"positive"} or
#'   \code{"negative"}), \code{relation}, \code{target} and
#'   \code{target_label} (the PR or GO term CL cites), \code{source},
#'   \code{complexes} (ComplexPortal accessions, when that is the source),
#'   \code{cited_on} and \code{cited_on_label} (the CL term carrying the
#'   relation), \code{distance} (0 for \code{curie} itself), and
#'   \code{on_panel} when \code{panel} is given.
#'
#' @examples
#' if (requireNamespace("ontoProc2", quietly = TRUE)) {
#'     panel <- readLines(system.file("extdata", "panels",
#'         "her2_xenium_breast.txt", package = "spatialDataJourneys"))
#'     m <- clMarkers("CL:0000625", panel = panel)
#'     m[m$on_panel, c("symbol", "direction", "source", "cited_on_label")]
#' }
#' @export
clMarkers <- function(curie, panel = NULL, inherit = TRUE, cl_db = NULL) {
    .assertCurie(curie)
    genes <- .panelGenes(panel)
    tab <- .clMarkerTable()
    .withCl(cl_db, function(con) {
        terms <- data.frame(curie = curie, distance = 0L)
        if (inherit) terms <- rbind(terms, .clWalk(con, curie, up = TRUE, max_depth = 1000L))
        m <- tab$markers[tab$markers$cl %in% terms$curie, ]
        cx <- m$source != "PR"
        if (any(cx)) {
            cited <- unique(m$target[cx])
            wider <- tab$go_ancestors$ancestor[tab$go_ancestors$go %in% cited]
            m <- m[!(cx & m$target %in% wider), ]
        }
        out <- data.frame(
            symbol = m$symbol, direction = m$direction, relation = m$relation,
            target = m$target, target_label = m$target_label, source = m$source,
            complexes = m$complexes, cited_on = m$cl,
            cited_on_label = .clLabels(con, m$cl),
            distance = terms$distance[match(m$cl, terms$curie)])
        if (!is.null(genes)) out$on_panel <- out$symbol %in% genes
        offPanel <- if (is.null(genes)) logical(nrow(out)) else !out$on_panel
        o <- order(out$direction != "positive", offPanel, out$distance, out$symbol)
        out <- out[o, ]
        rownames(out) <- NULL
        attr(out, "releases") <- tab$releases
        out
    })
}

## Relations from a set of CL terms to terms of another ontology, with
## predicate and object labels.
.clRelations <- function(con, terms, prefix) {
    r <- DBI::dbGetQuery(con, sprintf(
        "SELECT subject AS cited_on, predicate, object AS target FROM edge
         WHERE subject IN (%s) AND object LIKE '%s:%%'
           AND predicate <> 'rdfs:subClassOf'", .sqlIn(terms$curie), prefix))
    out <- data.frame(relation = .clLabels(con, r$predicate), predicate = r$predicate,
                      target = r$target, target_label = .clLabels(con, r$target),
                      cited_on = r$cited_on, cited_on_label = .clLabels(con, r$cited_on),
                      distance = terms$distance[match(r$cited_on, terms$curie)])
    out <- out[order(out$distance, out$relation, out$target_label), ]
    rownames(out) <- NULL
    out
}

## The anchor table of a reference: a shipped name or a data.frame.
.anchorTable <- function(ref) {
    if (is.data.frame(ref)) {
        a <- ref
    } else {
        dir <- system.file("extdata", "anchors", package = "spatialDataJourneys")
        have <- sub("\\.csv$", "", list.files(dir, pattern = "\\.csv$"))
        if (!(is.character(ref) && length(ref) == 1L && ref %in% have))
            stop("'ref' must be a data.frame with columns label and curie, or one of: ",
                 paste(have, collapse = ", "),
                 " (see listReferences(); references without an anchor table have none yet)")
        a <- utils::read.csv(file.path(dir, paste0(ref, ".csv")), stringsAsFactors = FALSE)
    }
    if (!all(c("label", "curie") %in% names(a)))
        stop("an anchor table needs columns 'label' and 'curie'")
    if (anyDuplicated(a$label)) stop("anchor table labels must be unique")
    a
}

#' Cell types of a reference, with their Cell Ontology anchor terms
#'
#' Each label of a cell type reference is mapped to one Cell Ontology (CL)
#' "anchor term" (see \code{inst/ADRs/cell-ontology-context.md}). The
#' package ships tentative anchor tables, not yet reviewed;
#' [listReferences()] shows which references have one (column
#' \code{anchors}).
#' \code{"wu_minor"} covers the 29 \code{celltype_minor} labels of Wu et
#' al. (2021), used for the HER2+ Xenium section.
#'
#' @param ref The name of a shipped anchor table, such as
#'   \code{"wu_minor"}, or a \code{data.frame} with columns \code{label}
#'   and \code{curie}.
#' @inheritParams clAncestors
#'
#' @return The anchor table with \code{cl_label}, the anchor term's CL
#'   label, after \code{curie}. Shipped tables also have \code{kind}
#'   (1: exact or near-exact; 2: coarser than the label; 3: neoplastic,
#'   anchored to the normal lineage), \code{neoplastic}, \code{status} and
#'   \code{note}. A \code{curie} not found in \code{cl.db} has
#'   \code{cl_label} \code{NA}, with a warning.
#'
#' @examples
#' if (requireNamespace("ontoProc2", quietly = TRUE))
#'     referenceCellTypes("wu_minor")
#' @export
referenceCellTypes <- function(ref = "wu_minor", cl_db = NULL) {
    a <- .anchorTable(ref)
    lab <- .withCl(cl_db, function(con) .clLabels(con, a$curie))
    if (anyNA(lab))
        warning("not found in cl.db: ", paste(unique(a$curie[is.na(lab)]), collapse = ", "),
                call. = FALSE)
    k <- match("curie", names(a))
    cbind(a[seq_len(k)], cl_label = lab, a[-seq_len(k)])
}

#' Cell Ontology context of one cell type of a reference
#'
#' For one label of a reference: its anchor term, the term's marker genes
#' (on the panel or not), its CL ancestors and descendants (with the
#' reference's labels anchored there), and its relations to GO and
#' UBERON. Relations asserted on ancestors are included and marked by
#' \code{cited_on} and \code{distance}.
#'
#' @param ref As for \code{\link{referenceCellTypes}}.
#' @param label One label of \code{ref}.
#' @param panel Optional gene symbols, or an object whose rownames are
#'   gene symbols.
#' @param tissue Optional UBERON id for the section, used to mark
#'   descendants as candidate refinements (see \code{\link{clDescendants}}).
#' @param max_depth Largest distance for descendants; \code{NULL} for all.
#' @inheritParams clAncestors
#'
#' @return A list of class \code{sdjCellTypeContext} with \code{data.frame}
#'   elements:
#'   \describe{
#'     \item{anchor}{one row: label, curie, CL label and definition, and
#'       the anchor table's other columns;}
#'     \item{markers}{from \code{\link{clMarkers}};}
#'     \item{ancestors, descendants}{from \code{\link{clAncestors}} and
#'       \code{\link{clDescendants}}, with \code{ref_labels}, the labels of
#'       \code{ref} anchored at that term;}
#'     \item{go}{CL relations of the term and its ancestors to GO terms:
#'       processes (\code{capable of}, \code{participates in}) and
#'       components, including the complexes resolved in \code{markers};}
#'     \item{anatomy}{CL relations of the term and its ancestors to UBERON
#'       terms (\code{part of}, \code{has soma location}, ...).}
#'   }
#'   Use \code{ctx$markers} etc.; \code{print()} shows a summary.
#'
#' @examples
#' if (requireNamespace("ontoProc2", quietly = TRUE)) {
#'     panel <- readLines(system.file("extdata", "panels",
#'         "her2_xenium_breast.txt", package = "spatialDataJourneys"))
#'     ctx <- cellTypeContext("wu_minor", "T cells CD8+", panel = panel,
#'                            tissue = "UBERON:0001911")
#'     print(ctx)
#'     print(ctx$markers[ctx$markers$on_panel, c("symbol", "direction", "source")])
#' }
#' @export
cellTypeContext <- function(ref, label, panel = NULL, tissue = NULL,
                            max_depth = 2L, cl_db = NULL) {
    a <- .anchorTable(ref)
    if (!(is.character(label) && length(label) == 1L && label %in% a$label))
        stop("'label' must be one of the labels of 'ref'")
    row <- a[a$label == label, , drop = FALSE]
    curie <- row$curie
    .withCl(cl_db, function(con) {
        def <- DBI::dbGetQuery(con, "SELECT value FROM has_text_definition_statement
                                     WHERE subject = ?", params = list(curie))$value
        k <- match("curie", names(row))
        anchor <- cbind(row[seq_len(k)], cl_label = .clLabels(con, curie),
                        definition = if (length(def)) def[1] else NA_character_,
                        row[-seq_len(k)])
        rownames(anchor) <- NULL
        refLabels <- function(ids) vapply(ids, function(i)
            paste(a$label[a$curie == i], collapse = "; "), "", USE.NAMES = FALSE)
        anc <- clAncestors(curie, cl_db = con)
        anc$ref_labels <- refLabels(anc$curie)
        des <- clDescendants(curie, max_depth = max_depth, tissue = tissue, cl_db = con)
        des$ref_labels <- refLabels(des$curie)
        terms <- rbind(data.frame(curie = curie, distance = 0L), anc[, c("curie", "distance")])
        go <- .clRelations(con, terms, "GO")
        tab <- .clMarkerTable()$markers
        go$in_markers <- go$predicate %in% c(.CL_POS, .CL_NEG) & go$target %in% tab$target
        out <- list(anchor = anchor,
                    markers = clMarkers(curie, panel = panel, cl_db = con),
                    ancestors = anc, descendants = des, go = go,
                    anatomy = .clRelations(con, terms, "UBERON"))
        structure(out, class = "sdjCellTypeContext",
                  ref = if (is.character(ref)) ref else "(data.frame)",
                  tissue = tissue, max_depth = max_depth,
                  panel_size = length(.panelGenes(panel)),
                  releases = .clMarkerTable()$releases)
    })
}

#' @export
print.sdjCellTypeContext <- function(x, ...) {
    an <- x$anchor
    cat(sprintf("%s (%s): %s %s\n", an$label, attr(x, "ref"), an$curie, an$cl_label))
    if (!is.na(an$definition)) cat(strwrap(an$definition, indent = 2, exdent = 2), sep = "\n")
    m <- x$markers
    pos <- m$direction == "positive"
    if ("on_panel" %in% names(m)) {
        cat(sprintf("markers: %d positive, %d negative genes; on the %d-gene panel: %d and %d\n",
                    length(unique(m$symbol[pos])), length(unique(m$symbol[!pos])),
                    attr(x, "panel_size"),
                    length(unique(m$symbol[pos & m$on_panel])),
                    length(unique(m$symbol[!pos & m$on_panel]))))
        show <- function(s) if (length(s)) paste(sort(unique(s)), collapse = " ") else "-"
        cat("  positive on panel:", show(m$symbol[pos & m$on_panel]), "\n")
        cat("  negative on panel:", show(m$symbol[!pos & m$on_panel]), "\n")
    } else {
        cat(sprintf("markers: %d positive, %d negative genes\n",
                    length(unique(m$symbol[pos])), length(unique(m$symbol[!pos]))))
    }
    cat(sprintf("ancestors: %d; parents: %s\n", nrow(x$ancestors),
                paste(x$ancestors$label[x$ancestors$distance == 1], collapse = "; ")))
    d <- x$descendants
    md <- attr(x, "max_depth")
    cat(sprintf("descendants%s: %d", if (is.null(md)) "" else sprintf(" (distance <= %d)", md),
                nrow(d)))
    if ("in_tissue" %in% names(d))
        cat(sprintf("; in %s: %d, not tied to anatomy: %d", attr(x, "tissue"),
                    sum(d$in_tissue %in% TRUE), sum(is.na(d$in_tissue))))
    cat("\n")
    cat(sprintf("GO relations: %d; UBERON relations: %d\n", nrow(x$go), nrow(x$anatomy)))
    cat("elements: ", paste(names(x), collapse = ", "), "\n", sep = "")
    invisible(x)
}
