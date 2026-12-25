## Cell Ontology context (R/ontology.R). The first two tests need only the
## files shipped in inst/extdata; the rest query cl.db, obtained through
## ontoProc2::semsql_connect(), which downloads it on first use.

test_that("the shipped marker table has the expected shape", {
    tab <- spatialDataJourneys:::.clMarkerTable()
    expect_named(tab, c("markers", "go_ancestors", "releases"))
    m <- tab$markers
    expect_true(all(c("cl", "predicate", "direction", "symbol", "target",
                      "source", "asserted") %in% names(m)))
    expect_true(all(grepl("^CL:[0-9]{7}$", m$cl)))
    expect_setequal(unique(m$direction), c("positive", "negative"))
    expect_true(all(m$source %in% c("PR", "ComplexPortal", "GO")))
    ## Decision 11: no negative relations through GO complexes
    expect_false(any(m$source != "PR" & m$direction == "negative"))
    expect_true(all(c("cl", "pr", "ComplexPortal") %in% names(tab$releases)))
})

test_that("the wu_minor anchor table and the HER2+ panel are well formed", {
    a <- spatialDataJourneys:::.anchorTable("wu_minor")
    expect_identical(nrow(a), 29L)
    expect_false(anyDuplicated(a$label) > 0)
    expect_true(all(grepl("^CL:[0-9]{7}$", a$curie)))
    expect_true(all(a$kind %in% 1:3))
    expect_identical(a$neoplastic == "yes", a$kind == 3L)
    expect_error(spatialDataJourneys:::.anchorTable("nope"), "wu_minor")
    p <- readLines(system.file("extdata", "panels", "her2_xenium_breast.txt",
                               package = "spatialDataJourneys"))
    expect_identical(length(p), 313L)
})

test_that("listReferences catalogues references and their anchor tables", {
    r <- listReferences()
    expect_true(all(c("name", "tissue", "n_types", "anchors", "getter") %in% names(r)))
    expect_false(anyDuplicated(r$name) > 0)
    expect_true(all(grepl("^UBERON:[0-9]{7}$", r$tissue)))
    ## every named anchor table is shipped, every getter is exported
    for (a in r$anchors[!is.na(r$anchors)])
        expect_s3_class(spatialDataJourneys:::.anchorTable(a), "data.frame")
    expect_true(all(r$getter[!is.na(r$getter)] %in%
                    getNamespaceExports("spatialDataJourneys")))
    expect_identical(r$n_types[r$name == "wu_minor"],
                     nrow(spatialDataJourneys:::.anchorTable("wu_minor")))
})

skip_on_cran()
skip_if_not_installed("ontoProc2")
skip_if_not_installed("DBI")
skip_if_not_installed("RSQLite")

panel <- readLines(system.file("extdata", "panels", "her2_xenium_breast.txt",
                               package = "spatialDataJourneys"))

test_that("every wu_minor anchor is a CL term", {
    rc <- referenceCellTypes("wu_minor")
    expect_false(anyNA(rc$cl_label))
    expect_identical(rc$cl_label[rc$label == "T cells CD8+"],
                     "CD8-positive, alpha-beta T cell")
})

test_that("CD8 T cell markers come through PR entailment and ComplexPortal", {
    m <- clMarkers("CL:0000625", panel = panel)
    on <- m[m$on_panel, ]
    pos <- on$symbol[on$direction == "positive"]
    ## CD8A/CD8B only by entailment from the CD8 co-receptor complex
    expect_true(all(c("CD8A", "CD8B") %in% pos))
    ## CD3 module through ComplexPortal, inherited from alpha-beta T cell
    cp <- on[on$source == "ComplexPortal", ]
    expect_setequal(unique(cp$symbol), c("CD247", "CD3D", "CD3E", "CD3G", "TRAC"))
    expect_true(all(cp$cited_on == "CL:0000789"))
    ## the most specific complex only: no rows from the general TCR complex
    expect_false("GO:0042101" %in% m$target)
    expect_identical(on$symbol[on$direction == "negative"], "CD4")
    expect_false(any(clMarkers("CL:0000625", inherit = FALSE)$distance > 0))
})

test_that("ancestors and descendants walk the subclass hierarchy", {
    a <- clAncestors("CL:0000625")
    expect_identical(a$curie[a$distance == 1], "CL:0000791")
    expect_true("CL:0000084" %in% a$curie)
    d <- clDescendants("CL:0002327", max_depth = 1, tissue = "UBERON:0001911")
    expect_true(all(d$distance == 1))
    expect_true(all(d$in_tissue))
    d <- clDescendants("CL:0000235", max_depth = 1, tissue = "UBERON:0001911")
    expect_false(d$in_tissue[d$label == "lung macrophage"])
    expect_true(is.na(d$in_tissue[d$label == "M0 macrophage"]))
})

test_that("cellTypeContext assembles the tables", {
    ctx <- cellTypeContext("wu_minor", "T cells CD8+", panel = panel,
                           tissue = "UBERON:0001911")
    expect_s3_class(ctx, "sdjCellTypeContext")
    expect_named(ctx, c("anchor", "markers", "ancestors", "descendants", "go", "anatomy"))
    expect_identical(ctx$ancestors$ref_labels[ctx$ancestors$curie == "CL:0000084"],
                     "Cycling T-cells")
    expect_false(any(ctx$anatomy$predicate == "rdfs:subClassOf"))
    expect_output(print(ctx), "CD8A CD8B")
    expect_error(cellTypeContext("wu_minor", "no such label"), "labels of 'ref'")
})
