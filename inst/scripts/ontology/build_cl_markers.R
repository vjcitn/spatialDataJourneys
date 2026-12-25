# build_cl_markers.R -- build the Cell Ontology (CL) marker table shipped
# as inst/extdata/ontology/cl_markers.rds and read by clMarkers().
#
# Standalone script, not package code. Implements Decisions 4 and 11 of
# inst/ADRs/cell-ontology-context.md.
#
# Usage:
#   Rscript build_cl_markers.R OUTDIR COMPLEXPORTAL_TSV
#
#   OUTDIR             receives cl_markers.rds
#   COMPLEXPORTAL_TSV  ComplexPortal's human complex table, downloaded from
#     https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv
#     into a directory of its own, with `curl -R` so the file keeps the
#     server's date, which is recorded as the release.
#
# Inputs from the Bioconductor caches: cl.db and pr.db through
# ontoProc2::semsql_connect() (pr.db is about 4 GB; a stale cached copy is
# refreshed by default), GO annotations from org.Hs.eg.db, the GO
# hierarchy from GO.db. Deterministic: no random steps.
#
# Every entailed marker relation is stored once, on the CL term where it
# originates (see "origin" below), with a flag saying whether CL asserts
# it there. Inheritance from CL ancestors, and the rule keeping only the
# most specific cited GO complex, are applied by clMarkers() at query
# time.
#
# Method:
#   PR (Decision 4): each CL relation to a PR term is resolved to the human
#     gene whose gene-level PR term it is, or is entailed to be a subclass
#     of (HGNC -> has_gene_template -> human PR protein -> gene-level PR).
#     Complexes, families and non-human proteins do not resolve.
#   GO complexes (Decision 11): each CL relation with a POSITIVE marker
#     predicate to a GO protein complex (a descendant of GO:0032991) is
#     resolved to ComplexPortal's subunits when ComplexPortal has a human
#     complex annotated to the term or a GO descendant, otherwise to
#     org.Hs.eg.db's genes annotated to it (GOALL, IEA and ND excluded).
#     Negative relations to GO complexes are not stored. ComplexPortal
#     subunits (UniProt accessions) map to HGNC symbols through the human
#     PR terms, whose ids are UniProt accessions.

suppressMessages({
  library(DBI)
  library(RSQLite)
  library(ontoProc2)
  library(org.Hs.eg.db)
  library(GO.db)
})

args <- commandArgs(TRUE)
if (length(args) != 2) stop("usage: Rscript build_cl_markers.R OUTDIR COMPLEXPORTAL_TSV")
outdir <- args[1]
cpx_tsv <- args[2]
if (!file.exists(cpx_tsv)) stop("ComplexPortal table not found: ", cpx_tsv)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

POS <- c("RO:0002104", "RO:0002292", "RO:0015015", "BFO:0000051", "CL:4030045")
NEG <- c("CL:4030046", "RO:0015016")
CPX_ROOT <- "GO:0032991"   # protein-containing complex

dbpath <- function(o) {
  con <- suppressMessages(semsql_connect(ontology = o))
  on.exit(disconnect(con))
  con@db_path
}
pr <- dbConnect(SQLite(), dbpath("pr"), flags = SQLITE_RO)
on.exit(dbDisconnect(pr))
invisible(dbExecute(pr, sprintf("ATTACH DATABASE '%s' AS cl", dbpath("cl"))))
q <- function(s) dbGetQuery(pr, s)
inlist <- function(x) paste0("'", unique(x), "'", collapse = ",")

release <- function(schema) {
  v <- q(sprintf("SELECT coalesce(value, object) AS v FROM %s.statements
                  WHERE subject NOT LIKE '_:%%'
                    AND predicate IN ('owl:versionIRI', 'owl:versionInfo')", schema))$v
  paste(unique(v), collapse = " ")
}
info <- org.Hs.eg_dbInfo()
cpx_date <- format(file.mtime(cpx_tsv), "%Y-%m-%d")
releases <- c(
  cl = release("cl"), pr = release("main"),
  org.Hs.eg.db = paste(as.character(packageVersion("org.Hs.eg.db")), "GO",
                       info$value[info$name == "GOEGSOURCEDATE"]),
  GO.db = as.character(packageVersion("GO.db")),
  ComplexPortal = paste("9606.tsv, file date", cpx_date))

## 1. HGNC gene -> human PR protein -> gene-level PR term
hg <- q("SELECT s.subject AS uri, l.value AS label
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
gl <- unique(m[!is.na(m$pr_gene), c("pr_gene", "symbol")])
up2sym <- unique(data.frame(uniprot = sub("^PR:", "", m$pr_human), symbol = m$symbol))

## Marker relations are taken from cl.entailed_edge, not cl.edge: CL often
## cites a complex (e.g. "T cell receptor co-receptor CD8") whose genes
## (CD8A, CD8B) are reached only by entailment. Each entailed relation is
## stored once, on the CL term where it originates: a term none of whose
## CL parents (asserted rdfs:subClassOf) has it. clMarkers() rebuilds a
## term's entailed set by inheritance over the same parents.
origin <- function(object_like, preds) {
  q(sprintf("SELECT e.subject AS cl, e.predicate, e.object AS target,
               EXISTS (SELECT 1 FROM cl.edge a WHERE a.subject = e.subject
                       AND a.predicate = e.predicate AND a.object = e.object) AS asserted
             FROM cl.entailed_edge e
             WHERE e.subject LIKE 'CL:%%' AND e.object LIKE '%s' AND e.predicate IN (%s)
               AND NOT EXISTS (
                 SELECT 1 FROM cl.edge p JOIN cl.entailed_edge pe
                   ON pe.subject = p.object AND pe.predicate = e.predicate AND pe.object = e.object
                 WHERE p.subject = e.subject AND p.predicate = 'rdfs:subClassOf'
                   AND p.object LIKE 'CL:%%')", object_like, inlist(preds)))
}

## 2. CL -> PR marker relations, resolved to genes
clpr <- origin("PR:%", c(POS, NEG))
dbWriteTable(pr, "temp_terms", data.frame(pr = unique(clpr$target)), temporary = TRUE)
anc <- q("SELECT t.pr, e.object AS anc FROM temp_terms t
          JOIN entailed_edge e ON e.subject = t.pr AND e.predicate = 'rdfs:subClassOf'")
anc <- unique(rbind(anc, data.frame(pr = unique(clpr$target), anc = unique(clpr$target))))
res <- unique(merge(anc, gl, by.x = "anc", by.y = "pr_gene"))
res$gene_level <- res$anc == res$pr
res <- res[, c("pr", "symbol", "gene_level")]
if (any(table(res$pr) > 1)) warning("some PR terms resolve to more than one gene")
prm <- merge(clpr, res, by.x = "target", by.y = "pr")
prm$source <- "PR"
prm$complexes <- NA_character_
cat("CL->PR marker relations at their origin:", nrow(clpr), "(asserted", sum(clpr$asserted),
    "); resolved to a gene:", nrow(prm), "\n")

## 3. CL -> GO complex relations (positive only), Decision 11. Targets are
## restricted to complexes CL itself cites, so that entailment up the GO
## hierarchy cannot reach "protein-containing complex" and its thousands
## of genes.
cited <- q(sprintf("SELECT DISTINCT object FROM cl.edge
                    WHERE subject LIKE 'CL:%%' AND object LIKE 'GO:%%'
                      AND predicate IN (%s)", inlist(POS)))$object
goanc <- AnnotationDbi::mget(cited, GOCCANCESTOR, ifnotfound = NA)
iscx <- vapply(cited, function(g) g == CPX_ROOT || CPX_ROOT %in% goanc[[g]], TRUE)
cxg <- cited[iscx]
clgo <- origin("GO:%", POS)
clgo <- clgo[clgo$target %in% cxg, ]

cp <- read.delim(cpx_tsv, quote = "", check.names = FALSE, stringsAsFactors = FALSE)
need <- c("#Complex ac", "Go Annotations", "Expanded participant list")
if (!all(need %in% names(cp))) stop("unexpected ComplexPortal columns; expected ", paste(need, collapse = ", "))
cp_go <- lapply(strsplit(cp[["Go Annotations"]], "|", fixed = TRUE), function(v) sub("\\(.*", "", v))
cp_up <- lapply(strsplit(cp[["Expanded participant list"]], "|", fixed = TRUE),
                function(v) sub("\\(.*", "", sub("-PRO_.*|-[0-9]+$", "", v)))

ga <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = cxg, keytype = "GOALL",
                                             columns = c("SYMBOL", "EVIDENCEALL")))
ga <- ga[!is.na(ga$SYMBOL) & !ga$EVIDENCEALL %in% c("IEA", "ND"), ]

genes <- vector("list", length(cxg))
for (i in seq_along(cxg)) {
  g <- cxg[i]
  off <- c(g, na.omit(unlist(AnnotationDbi::mget(g, GOCCOFFSPRING, ifnotfound = NA))))
  hit <- which(vapply(cp_go, function(v) any(v %in% off), TRUE))
  if (length(hit)) {
    s <- unique(up2sym$symbol[up2sym$uniprot %in% unlist(cp_up[hit])])
    genes[[i]] <- data.frame(target = rep(g, length(s)), symbol = s, source = "ComplexPortal",
                             complexes = paste(cp[["#Complex ac"]][hit], collapse = ","))
  } else {
    s <- unique(ga$SYMBOL[ga$GOALL == g])
    genes[[i]] <- data.frame(target = rep(g, length(s)), symbol = s, source = rep("GO", length(s)),
                             complexes = rep(NA_character_, length(s)))
  }
}
genes <- do.call(rbind, genes)
gom <- merge(clgo, genes, by = "target")
gom$gene_level <- TRUE
cat("CL->GO complex relations (positive) at their origin:", nrow(clgo), "on", length(cxg), "complexes; gene rows:", nrow(gom), "\n")

## 4. Assemble
cols <- c("cl", "predicate", "target", "symbol", "source", "complexes", "asserted", "gene_level")
mk <- rbind(prm[, cols], gom[, cols])
mk$asserted <- as.logical(mk$asserted)
mk$direction <- ifelse(mk$predicate %in% POS, "positive", "negative")
## One gene reached through several targets or entailed predicates on the
## same term (e.g. CD8A through the CD8 complex, its chain and isoforms):
## keep the asserted rows if any, otherwise one row, preferring a
## gene-level PR target.
mk <- mk[order(mk$cl, mk$direction, mk$symbol, mk$source, !mk$asserted, !mk$gene_level, mk$target), ]
grp <- paste(mk$cl, mk$direction, mk$symbol, mk$source)
anyA <- ave(mk$asserted, grp, FUN = any)
keep <- ifelse(anyA, mk$asserted, !duplicated(grp))
mk <- mk[keep, ]
lab <- q(sprintf("SELECT subject, value FROM cl.rdfs_label_statement WHERE subject IN (%s)",
                 inlist(c(mk$target, mk$predicate))))
lab <- lab[!duplicated(lab$subject), ]
lab <- setNames(lab$value, lab$subject)
gol <- Term(cxg)
mk$target_label <- ifelse(mk$source == "PR", unname(lab[mk$target]), unname(gol[mk$target]))
mk$relation <- unname(lab[mk$predicate])
mk <- mk[order(mk$cl, mk$direction, mk$symbol),
         c("cl", "predicate", "relation", "direction", "symbol", "target", "target_label",
           "source", "complexes", "asserted")]
rownames(mk) <- NULL

ga_pairs <- do.call(rbind, lapply(cxg, function(g) {
  a <- intersect(goanc[[g]], cxg)
  data.frame(go = rep(g, length(a)), ancestor = a)
}))

out <- list(markers = mk, go_ancestors = ga_pairs, releases = releases)
saveRDS(out, file.path(outdir, "cl_markers.rds"), compress = "xz")
cat("rows:", nrow(mk), "; CL terms:", length(unique(mk$cl)), "; by source:",
    paste(names(table(mk$source)), table(mk$source), collapse = ", "), "\n")
print(releases)
