## Build the two whole-transcriptome breast references fitted to the HER2+
## Xenium sections (Rep1, her2posStore(); Rep2, her2posRep2Store()):
##
##  ref_her2pos_flex.rds   Chromium Flex (scFFPE-seq) on curls of the SAME
##      FFPE block as the HER2+ Xenium sections (Janesick et al. 2023),
##      GEO GSM7782698; labels from GSE243275_Barcode_Cell_Type_Matrices.xlsx
##      sheet "scFFPE-Seq". Hybrid labels (annotated doublets) are dropped.
##      17 types.
##  ref_wu_major_minor.rds Wu et al. 2021 Nat Genet breast cancer atlas,
##      GEO GSE176078, 26 tumours (3' Chromium), with BOTH label levels in
##      colData: celltype_major (9 types; metadata(ref)$labelCol) and
##      celltype_minor (29). Every cell has both, so one object serves
##      both levels: set metadata(ref)$labelCol <- "celltype_minor" to fit
##      at the finer one. RCTD sees only the counts and the column labelCol
##      names, so this fits exactly as a reference built at that level.
##
## Moved from ~/PUNKST/rctd/build_refs.R and build_wu_minor.R (2026-12-18),
## which wrote ref_flex.rds, ref_wu.rds and ref_wu_minor.rds. The counts
## and labels here are the same (checked on 2026-12-30); the journeys differ
## (time stamps, and the Wu note on the second level).
##
##   SDJ_GEO_DIR=/path/to/geo SDJ_OUT_DIR=/path/to/out \
##       Rscript build_breast_refs.R
##
## SDJ_GEO_DIR holds the three GEO files below. Any that is missing is
## downloaded there (about 720 MB in all); all are MD5-checked. Wu's tar is
## unpacked into SDJ_GEO_DIR/Wu_etal_2021_BRCA_scRNASeq (2.4 GB) if absent.
## SDJ_OUT_DIR receives the two references and session.txt. Nothing here
## is stochastic. Needs DropletUtils and readxl.

need <- function(v) {
    x <- Sys.getenv(v)
    if (!nzchar(x)) stop(v, " is not set")
    x
}
options(error = function() quit(save = "no", status = 1L), width = 120,
        timeout = 3600)
suppressPackageStartupMessages({
    library(spatialDataJourneys); library(SummarizedExperiment); library(Matrix)
})
for (p in c("DropletUtils", "readxl"))
    if (!requireNamespace(p, quietly = TRUE)) stop("needs ", p)
dl  <- need("SDJ_GEO_DIR")
out <- need("SDJ_OUT_DIR")
if (!dir.exists(dl))  stop("SDJ_GEO_DIR does not exist: ", dl)
if (!dir.exists(out)) stop("SDJ_OUT_DIR does not exist: ", out)

geo <- "https://ftp.ncbi.nlm.nih.gov/geo/"
src <- data.frame(
    file = c("GSM7782698_count_raw_feature_bc_matrix.h5",
             "GSE243275_Barcode_Cell_Type_Matrices.xlsx",
             "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz"),
    url  = paste0(geo, c(
        "samples/GSM7782nnn/GSM7782698/suppl/GSM7782698_count_raw_feature_bc_matrix.h5",
        "series/GSE243nnn/GSE243275/suppl/GSE243275_Barcode_Cell_Type_Matrices.xlsx",
        "series/GSE176nnn/GSE176078/suppl/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz")),
    md5  = c("293ab44068641eaed9f2511d4c23caa9",
             "2291b8fe67c0cef5cd1ee0d70559ad75",
             "e6d9df4a627bdd60cb4898be2ede77cd"))
for (i in seq_len(nrow(src))) {
    f <- file.path(dl, src$file[i])
    if (!file.exists(f)) {
        cat("downloading", src$url[i], "\n")
        utils::download.file(src$url[i], f, mode = "wb", quiet = TRUE)
    }
    if (tools::md5sum(f) != src$md5[i])
        stop("MD5 mismatch: ", f, " (expected ", src$md5[i], ")")
}
cat("GEO files present, MD5s match\n")

panel <- readLines(system.file("extdata", "panels", "her2_xenium_breast.txt",
                               package = "spatialDataJourneys"))
panel <- panel[nzchar(panel) & !startsWith(panel, "#")]

## ---- flex ---------------------------------------------------------------
ann <- as.data.frame(readxl::read_excel(file.path(dl, src$file[2]), "scFFPE-Seq"))
cat("flex annotations:", nrow(ann), "barcodes\n"); print(sort(table(ann$Annotation)))
fx <- DropletUtils::read10xCounts(file.path(dl, src$file[1]), col.names = TRUE)
cat("flex matrix:", dim(fx), " feature types:",
    paste(names(table(rowData(fx)$Type)), collapse = ","), "\n")
fx <- fx[rowData(fx)$Type == "Gene Expression", ]
m <- as(counts(fx), "dgCMatrix")
rownames(m) <- rowData(fx)$Symbol
m <- m[!duplicated(rownames(m)), ]
hit <- match(ann$Barcode, colnames(m))
cat("annotated barcodes found in matrix:", sum(!is.na(hit)), "of", nrow(ann), "\n")
ann <- ann[!is.na(hit), ]
hyb <- grep("Hybrid", unique(ann$Annotation), value = TRUE, ignore.case = TRUE)
ref_flex <- cellTypeReference(m[, ann$Barcode], ann$Annotation,
    source = c("GEO GSM7782698 (Chromium Flex, Janesick et al. 2023, same block)",
               "labels: GSE243275_Barcode_Cell_Type_Matrices.xlsx sheet scFFPE-Seq"),
    drop_types = hyb, labelCol = "Annotation",
    notes = sprintf("hybrid (annotated doublet) labels dropped: %s",
                    paste(hyb, collapse = "; ")))
saveRDS(ref_flex, file.path(out, "ref_her2pos_flex.rds"))
rm(fx, m); invisible(gc())

## ---- wu -----------------------------------------------------------------
wd <- file.path(dl, "Wu_etal_2021_BRCA_scRNASeq")
if (!dir.exists(wd)) untar(file.path(dl, src$file[3]), exdir = dl)
w <- as(readMM(file.path(wd, "count_matrix_sparse.mtx")), "dgCMatrix")
rownames(w) <- readLines(file.path(wd, "count_matrix_genes.tsv"))
colnames(w) <- readLines(file.path(wd, "count_matrix_barcodes.tsv"))
## Wu's annotation predates five HGNC renames that the Xenium panel uses
alias <- c(SDPR = "CAVIN2", PROL1 = "OPRPN", KIAA0101 = "PCLAF",
           C8orf4 = "TCIM", FAM46C = "TENT5C")
stopifnot(all(names(alias) %in% rownames(w)), !any(alias %in% rownames(w)))
rownames(w)[match(names(alias), rownames(w))] <- alias
md <- read.csv(file.path(wd, "metadata.csv"), row.names = 1)
cat("wu:", dim(w), " metadata columns:", paste(names(md), collapse = ","), "\n")
stopifnot(identical(rownames(md), colnames(w)),
          !anyNA(md$celltype_major), !anyNA(md$celltype_minor))
## each minor type lies within one major type
mm <- unique(md[, c("celltype_minor", "celltype_major")])
stopifnot(!anyDuplicated(mm$celltype_minor))
print(sort(table(md$celltype_major))); print(sort(table(md$celltype_minor)))
minor_tab <- table(md$celltype_minor)
ref_wu <- cellTypeReference(w, md$celltype_major,
    source = "GEO GSE176078 (Wu et al. 2021 Nat Genet, 26 tumours, 3' Chromium)",
    labelCol = "celltype_major",
    notes = c(sprintf("renamed to current HGNC symbols: %s",
                      paste(names(alias), alias, sep = "->", collapse = ",")),
              sprintf(paste0("colData also holds celltype_minor, %d types: %s; ",
                             "set metadata(ref)$labelCol <- \"celltype_minor\" ",
                             "to fit at that level"),
                      length(minor_tab),
                      paste(sprintf("%s=%d", names(minor_tab), as.integer(minor_tab)),
                            collapse = ","))))
stopifnot(identical(colnames(ref_wu), rownames(md)))   # no cell was dropped
colData(ref_wu)$celltype_minor <- factor(md$celltype_minor)
saveRDS(ref_wu, file.path(out, "ref_wu_major_minor.rds"))

## ---- checks against the HER2+ panel ---------------------------------------
check <- function(r, nm) {
    cat("\n====", nm, "\n"); print(journey(r))
    cat("panel genes in reference:", length(intersect(panel, rownames(r))),
        "of", length(panel), "; missing:",
        paste(setdiff(panel, rownames(r)), collapse = " "), "\n")
    print(validateReference(r, panel, rctdParams(ref_UMI_min = 25), error = FALSE))
}
check(ref_flex, "flex")
check(ref_wu, "wu, celltype_major")
metadata(ref_wu)$labelCol <- "celltype_minor"
check(ref_wu, "wu, celltype_minor")

writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
print(tools::md5sum(file.path(out, c("ref_her2pos_flex.rds", "ref_wu_major_minor.rds"))))
