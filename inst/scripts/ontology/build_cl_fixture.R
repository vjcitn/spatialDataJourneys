## Builds a small cl.db for tests, examples and CI, where the full
## semantic SQL cl.db (~550 MB) is not cached and must not be downloaded.
##
## Usage:
##   Rscript inst/scripts/ontology/build_cl_fixture.R OUTFILE [all|seeds]
##
## The full cl.db comes from ontoProc2::semsql_connect(ontology = "cl"),
## or from the file named by the env var SDJ_CL_DB if that is set.
##
## The fixture holds only what R/ontology.R queries, under the same names,
## so the package's SQL runs on it unchanged:
##   edge           table  (a view in cl.db), rows whose subject is in scope
##   entailed_edge  table, part_of (BFO:0000050) -> UBERON rows in scope
##   statements     table, the release stamp, plus rdfs:label rows for every
##                  CURIE the fixture mentions and IAO:0000115 definitions
##                  for the CL terms in scope
##   rdfs_label_statement, has_text_definition_statement
##                  views over statements, defined as in cl.db
##
## Scope:
##   all    every CL term. Answers every query the package makes exactly as
##          the full cl.db does.
##   seeds  the Wu minor anchors and the CL terms the tests, examples and
##          vignette name, with all their ancestors and their descendants
##          to distance 2 (cellTypeContext's default max_depth). Correct only
##          for queries that stay inside that set.

args <- commandArgs(TRUE)
if (!length(args) || length(args) > 2L)
    stop("usage: Rscript build_cl_fixture.R OUTFILE [all|seeds]")
out <- args[1]
scope <- if (length(args) == 2L) match.arg(args[2], c("all", "seeds")) else "all"
if (file.exists(out)) stop(out, " exists; remove it first")

src <- Sys.getenv("SDJ_CL_DB")
if (!nzchar(src))
    src <- suppressMessages(ontoProc2::semsql_connect(ontology = "cl"))@db_path
con <- DBI::dbConnect(RSQLite::SQLite(), src, flags = RSQLite::SQLITE_RO)
on.exit(DBI::dbDisconnect(con))
q <- function(sql, ...) DBI::dbGetQuery(con, sql, ...)
inList <- function(x) paste0("'", gsub("'", "''", unique(x)), "'", collapse = ",")

sub_cl <- q("SELECT subject, object FROM edge WHERE predicate = 'rdfs:subClassOf'
             AND subject LIKE 'CL:%' AND object LIKE 'CL:%'")

if (scope == "all") {
    terms <- unique(c(sub_cl$subject, sub_cl$object,
                      q("SELECT subject FROM rdfs_label_statement
                         WHERE subject LIKE 'CL:%'")$subject))
} else {
    anchors <- utils::read.csv(file.path("inst", "extdata", "anchors", "wu_minor.csv"))
    named <- c("CL:0000084", "CL:0000235", "CL:0000625", "CL:0000789",
               "CL:0000791", "CL:0002327")
    seeds <- unique(c(anchors$curie[nzchar(anchors$curie) & !is.na(anchors$curie)], named))
    ## ancestors: walk up to the root
    up <- seeds
    repeat {
        nxt <- setdiff(sub_cl$object[sub_cl$subject %in% up], up)
        if (!length(nxt)) break
        up <- c(up, nxt)
    }
    ## descendants to distance 2
    down <- seeds; frontier <- seeds
    for (d in 1:2) {
        frontier <- setdiff(sub_cl$subject[sub_cl$object %in% frontier], down)
        down <- c(down, frontier)
    }
    terms <- unique(c(up, down))
}

edge <- q(sprintf("SELECT subject, predicate, object FROM edge WHERE subject IN (%s)",
                  inList(terms)))
ent <- q(sprintf("SELECT subject, predicate, object FROM entailed_edge
                  WHERE predicate = 'BFO:0000050' AND object LIKE 'UBERON:%%'
                    AND subject IN (%s)", inList(terms)))
mentioned <- unique(c(terms, edge$predicate, edge$object, ent$object))
stmt <- rbind(
    q("SELECT * FROM statements WHERE subject NOT LIKE '_:%'
       AND predicate IN ('owl:versionIRI', 'owl:versionInfo')"),
    q(sprintf("SELECT * FROM statements WHERE predicate = 'rdfs:label'
               AND subject IN (%s)", inList(mentioned))),
    q(sprintf("SELECT * FROM statements WHERE predicate = 'IAO:0000115'
               AND subject IN (%s)", inList(terms))))
## The marker the package looks for (.clFixtureNote in R/ontology.R): a
## fixture announces itself, so its results are not taken for the full CL.
release <- stmt$value[stmt$predicate == "owl:versionInfo"][1]
stmt <- rbind(stmt, data.frame(
    stanza = "sdj:fixture", subject = "sdj:fixture", predicate = "rdfs:comment",
    object = NA_character_,
    value = sprintf(paste0("spatialDataJourneys test fixture, scope '%s': %d of the ",
                           "CL terms of release %s%s"),
                    scope, length(terms), release,
                    if (scope == "seeds") paste0(" (the Wu minor anchors and the ",
                        "terms the tests, examples and vignette use, with their ",
                        "ancestors and descendants to distance 2)") else ""),
    datatype = "xsd:string", language = NA_character_, graph = NA_character_))

fx <- DBI::dbConnect(RSQLite::SQLite(), out)
DBI::dbWriteTable(fx, "edge", edge)
DBI::dbWriteTable(fx, "entailed_edge", ent)
DBI::dbWriteTable(fx, "statements", stmt)
for (v in q("SELECT sql FROM sqlite_master WHERE name IN
             ('rdfs_label_statement', 'has_text_definition_statement')")$sql)
    invisible(DBI::dbExecute(fx, v))
invisible(DBI::dbExecute(fx, "CREATE INDEX edge_s ON edge(subject)"))
invisible(DBI::dbExecute(fx, "CREATE INDEX edge_o ON edge(object)"))
invisible(DBI::dbExecute(fx, "CREATE INDEX ent_s ON entailed_edge(subject)"))
invisible(DBI::dbExecute(fx, "CREATE INDEX stmt_s ON statements(subject, predicate)"))
invisible(DBI::dbExecute(fx, "VACUUM"))
DBI::dbDisconnect(fx)

cat(sprintf("scope %s: %d CL terms, %d edge, %d entailed_edge, %d statements; %s bytes\n",
            scope, length(terms), nrow(edge), nrow(ent), nrow(stmt),
            format(file.size(out), big.mark = ",")))
