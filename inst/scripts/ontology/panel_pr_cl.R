# panel_pr_cl.R -- connect a section's gene panel to Cell Ontology (CL)
# marker relations through the Protein Ontology (PR).
#
# Standalone script, not package code. Supports
# inst/ADRs/cell-ontology-context.md ("Panel genes, PR and CL").
#
# Usage:
#   Rscript panel_pr_cl.R OUTDIR PANEL [PANEL ...]
#
# Each PANEL is NAME=SOURCE or NAME=SOURCE@TISSUE, where
#   NAME    labels the outputs, e.g. her2;
#   SOURCE  is "xenpanc" (the package's published result, via
#           xenpancResult()), a result or section saved as .rds (its
#           rownames are the panel), or a .txt file with one gene per line;
#   TISSUE  is an optional UBERON CURIE, e.g. UBERON:0001911 (mammary
#           gland). CL terms entailed to be part of it are reported.
# Optionally, ANCHORS=NAME:path.csv names a CSV with columns label,curie
# for panel NAME: the panel markers of each anchor term, including those
# inherited from its CL ancestors, are reported.
# inst/scripts/ontology/her2_anchors.csv holds the ADR's tentative HER2+
# anchors.
#
# Example:
#   Rscript panel_pr_cl.R out \
#     her2=result_wu_minor.rds@UBERON:0001911 \
#     xenpanc=xenpanc@UBERON:0001264 \
#     ANCHORS=her2:inst/scripts/ontology/her2_anchors.csv
#
# The semantic SQL databases come from ontoProc2::semsql_connect(), which
# downloads them on first use (pr.db is about 4 GB uncompressed) and, by
# default, refreshes a stale cached copy. The releases used are written
# to OUTDIR/releases.txt. Deterministic: no random steps.
#
# Method (Decision 4 of the ADR: PR's own cross-references):
#   panel symbol -> HGNC gene class in pr.db, labelled "SYMBOL (human)"
#   -> human PR protein (edge obo:pr#has_gene_template)
#   -> its gene-level PR parent (rdfs:subClassOf, "Category=gene").
#   A PR term cited by CL resolves to a gene when it is, or is entailed
#   to be a subclass of, that gene-level term. Complexes, families and
#   non-human proteins do not resolve and are listed.
#   Marker relations are CL edges whose subject is a CL term and whose
#   object is a PR term. Retired panel symbols (e.g. QARS for QARS1) do
#   not match and are listed; hgnc.db's previous symbols would fix this.

suppressMessages({
  library(DBI)
  library(RSQLite)
  library(ontoProc2)
})

args <- commandArgs(TRUE)
if (length(args) < 2) stop("usage: Rscript panel_pr_cl.R OUTDIR NAME=SOURCE[@TISSUE] ...")
outdir <- args[1]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
spec <- args[-1]
anchors_spec <- sub("^ANCHORS=", "", spec[startsWith(spec, "ANCHORS=")])
spec <- spec[!startsWith(spec, "ANCHORS=")]
if (length(anchors_spec) > 1 || (length(anchors_spec) && !grepl("^[^:]+:", anchors_spec)))
  stop("give anchors once, as ANCHORS=NAME:path.csv")
if (!length(spec) || !all(grepl("^[A-Za-z0-9_.-]+=", spec)))
  stop("each panel must be given as NAME=SOURCE[@TISSUE]")

dbpath <- function(o) {
  con <- semsql_connect(ontology = o)
  on.exit(disconnect(con))
  con@db_path
}
pr <- dbConnect(SQLite(), dbpath("pr"), flags = SQLITE_RO)
invisible(dbExecute(pr, sprintf("ATTACH DATABASE '%s' AS cl", dbpath("cl"))))
q <- function(s) dbGetQuery(pr, s)

release <- function(schema) {
  v <- q(sprintf("SELECT coalesce(value, object) AS v FROM %s.statements
                  WHERE predicate IN ('owl:versionIRI', 'owl:versionInfo')", schema))$v
  paste(v, collapse = " ")
}
writeLines(c(paste("pr:", release("main")), paste("cl:", release("cl"))),
           file.path(outdir, "releases.txt"))

## 1. HGNC gene -> human PR protein -> gene-level PR term
hg <- q("SELECT s.subject AS uri, s.value AS hgnc, l.value AS label
         FROM statements s JOIN rdfs_label_statement l ON l.subject = s.subject
         WHERE s.predicate = 'oio:id' AND s.value LIKE 'HGNC:%'")
hg$symbol <- sub(" \\(human\\)$", "", hg$label)
tmpl <- q("SELECT subject AS pr_human, object AS uri FROM edge
           WHERE predicate = 'obo:pr#has_gene_template'")
glev <- q("SELECT e.subject AS pr_human, e.object AS pr_gene FROM edge e
           JOIN statements c ON c.subject = e.object
             AND c.predicate = 'rdfs:comment' AND c.value LIKE 'Category=gene%'
           WHERE e.predicate = 'rdfs:subClassOf'
             AND e.subject IN (SELECT subject FROM edge
                               WHERE predicate = 'obo:pr#has_gene_template')")
m <- merge(merge(hg, tmpl, by = "uri"), glev, by = "pr_human", all.x = TRUE)
m <- m[, c("symbol", "hgnc", "pr_human", "pr_gene")]
write.csv(m, file.path(outdir, "hgnc_pr.csv"), row.names = FALSE)

## 2. PR terms cited by CL terms, resolved to genes
clpr <- q("SELECT subject AS cl, predicate, object AS pr FROM cl.edge
           WHERE subject LIKE 'CL:%' AND object LIKE 'PR:%'")
cited <- unique(clpr$pr)
gl <- unique(m[!is.na(m$pr_gene), c("pr_gene", "symbol", "hgnc")])
# A PR term resolves to the gene whose gene-level term it is, or is
# entailed to be a subclass of.
resolve <- function(terms) {
  dbWriteTable(pr, "temp_terms", data.frame(pr = unique(terms)), temporary = TRUE, overwrite = TRUE)
  anc <- q("SELECT t.pr, e.object AS anc FROM temp_terms t
            JOIN entailed_edge e ON e.subject = t.pr AND e.predicate = 'rdfs:subClassOf'")
  anc <- rbind(anc, data.frame(pr = unique(terms), anc = unique(terms)))
  r <- unique(merge(anc, gl, by.x = "anc", by.y = "pr_gene")[, c("pr", "symbol", "hgnc")])
  if (any(table(r$pr) > 1)) warning("some PR terms resolve to more than one gene")
  r
}
ca <- resolve(cited)
prlab <- q(sprintf("SELECT subject, value FROM rdfs_label_statement WHERE subject IN (%s)",
                   paste0("'", cited, "'", collapse = ",")))
unres <- setdiff(cited, ca$pr)
write.csv(data.frame(pr = unres, label = prlab$value[match(unres, prlab$subject)]),
          file.path(outdir, "cl_pr_unresolved.csv"), row.names = FALSE)

edges <- merge(clpr, ca, by = "pr")
cllab <- q("SELECT subject, value FROM cl.rdfs_label_statement WHERE subject LIKE 'CL:%'")
lab <- setNames(cllab$value, cllab$subject)
edges$cl_label <- unname(lab[edges$cl])
POS <- c("RO:0002104", "RO:0002292", "RO:0015015", "BFO:0000051", "CL:4030045")
NEG <- c("CL:4030046", "RO:0015016")
edges$direction <- ifelse(edges$predicate %in% POS, "positive",
                   ifelse(edges$predicate %in% NEG, "negative", "other"))

cat("CL-cited PR terms:", length(cited), "; resolved to one gene:",
    length(unique(ca$pr)), "; unresolved:", length(unres), "\n")

## 3. Per panel
panel_genes <- function(src) {
  if (src == "xenpanc") {
    suppressMessages(library(spatialDataJourneys))
    return(rownames(readRDS(xenpancResult())))
  }
  if (!file.exists(src)) stop("panel source not found: ", src)
  if (grepl("\\.txt$", src)) return(readLines(src))
  suppressMessages(library(SummarizedExperiment))
  rownames(readRDS(src))
}
tissue_terms <- function(u) {
  q(sprintf("SELECT DISTINCT subject FROM cl.entailed_edge
             WHERE predicate = 'BFO:0000050' AND object = '%s'
               AND subject LIKE 'CL:%%'", u))$subject
}

panels <- vector("list", length(spec))
for (k in seq_along(spec)) {
  nm <- sub("=.*", "", spec[k])
  rest <- sub("^[^=]*=", "", spec[k])
  src <- sub("@.*", "", rest)
  tis <- if (grepl("@", rest)) sub(".*@", "", rest) else NA_character_
  g <- unique(panel_genes(src))
  panels[[k]] <- list(name = nm, genes = g)
  e <- edges[edges$symbol %in% g, ]
  write.csv(e[order(e$symbol, e$cl), c("symbol", "hgnc", "pr", "predicate", "direction", "cl", "cl_label")],
            file.path(outdir, paste0(nm, "_edges.csv")), row.names = FALSE)
  nohg <- setdiff(g, m$symbol)
  tg <- sort(table(e$symbol), decreasing = TRUE)
  lines <- c(
    sprintf("panel %s: %d genes", nm, length(g)),
    sprintf("  found as HGNC symbols in pr.db: %d", length(g) - length(nohg)),
    sprintf("  not found (retired symbols or no human PR term): %s", paste(nohg, collapse = " ")),
    sprintf("  genes that are CL markers: %d", length(tg)),
    sprintf("  marker relations: %d (positive %d, negative %d)", nrow(e),
            sum(e$direction == "positive"), sum(e$direction == "negative")),
    sprintf("  CL terms with a panel marker: %d", length(unique(e$cl))),
    sprintf("  marker genes (relations): %s", paste0(names(tg), "(", tg, ")", collapse = " ")))
  if (!is.na(tis)) {
    tt <- tissue_terms(tis)
    et <- e[e$cl %in% tt, ]
    lines <- c(lines, sprintf("  CL terms part of %s: %d; with a panel marker: %d%s", tis,
      length(tt), length(unique(et$cl)),
      if (nrow(et)) paste0(" (", paste(unique(paste0(et$cl_label, ": ", et$symbol)), collapse = "; "), ")") else ""))
  }
  writeLines(lines, file.path(outdir, paste0(nm, "_summary.txt")))
  cat(lines, sep = "\n")
}

## 4. Inherited panel markers of anchor terms
if (length(anchors_spec)) {
  anm <- sub(":.*", "", anchors_spec)
  a <- read.csv(sub("^[^:]*:", "", anchors_spec), stringsAsFactors = FALSE)
  stopifnot(all(c("label", "curie") %in% names(a)))
  p <- Filter(function(z) z$name == anm, panels)
  if (!length(p)) stop("ANCHORS names panel '", anm, "', which was not given")
  p <- p[[1]]
  dbWriteTable(pr, "temp_anchor", data.frame(cl = unique(a$curie)), temporary = TRUE)
  ee <- q("SELECT e.subject AS cl, e.predicate, e.object AS pr FROM cl.entailed_edge e
           JOIN temp_anchor t ON t.cl = e.subject WHERE e.object LIKE 'PR:%'")
  ee <- merge(ee, resolve(ee$pr), by = "pr")
  {
    ep <- ee[ee$symbol %in% p$genes, ]
    f <- function(cu, P) paste(sort(unique(ep$symbol[ep$cl == cu & ep$predicate %in% P])), collapse = ",")
    out <- data.frame(label = a$label, curie = a$curie, term = unname(lab[a$curie]),
                      positive = vapply(a$curie, f, "", P = POS),
                      negative = vapply(a$curie, f, "", P = NEG), row.names = NULL)
    write.csv(out, file.path(outdir, paste0(p$name, "_anchor_markers.csv")), row.names = FALSE)
    cat("\nanchor markers on panel", p$name, "\n")
    print(out, right = FALSE)
  }
}
dbDisconnect(pr)
