# ADR: Cell Ontology terms, context and marker evidence for cell-type calls

- **Status:** Proposed. Eight directions were decided by Vince on
  2026-12-24 (see Decisions so far). The rest is open.
- **Date:** 2026-12-24
- **Related:** `inst/ADRs/multi-reference-design.md` (comparing fits;
  this ADR supplies a shared vocabulary for it) and the design
  constraints in `CLAUDE.md`.

## Terms and symbols

Every symbol used later in this document is defined here.

### Ontologies and resources

| Term | Meaning |
|---|---|
| CL | The Cell Ontology: cell types in a subclass hierarchy, with relations to anatomy, function and marker proteins. |
| PR | The Protein Ontology: proteins and gene products. CL states markers as relations from a CL term to PR terms. |
| UBERON | The anatomy ontology, e.g. UBERON:0001911 (mammary gland), UBERON:0001264 (pancreas). |
| MONDO | A disease ontology, e.g. MONDO:0006244 (HER2 positive breast carcinoma). |
| NCIt | The NCI Thesaurus, which includes neoplasm and neoplastic-cell hierarchies. |
| HGNC | The human gene nomenclature committee's gene symbols, the names of the panel genes. |
| CURIE | A compact term identifier, `PREFIX:local`, e.g. `CL:0000084`. |
| semantic SQL | One SQLite database per ontology, published at `semanticsql.berkeleybop.io`. Its tables include `statements`, `edge` (asserted relations), `entailed_edge` (relations a reasoner derives, including through ancestors) and `rdfs_label_statement`. |
| `con` | A connection to one of these databases: `con <- ontoProc2::semsql_connect(ontology = "cl")`, an object of class `SemsqlConn`. Queries go through `ontoProc2::run_query(con, sql)`. |
| release | The dated version of an ontology inside a database, read from its `owl:versionIRI` statement. |

### Package objects

| Symbol | Meaning |
|---|---|
| `ref` | A reference: a `SummarizedExperiment` of counts (genes × reference cells) with a cell-type label column, made by `cellTypeReference()` or `seuratToReference()`. |
| `x` | The section: `x <- table(sd)`, where `sd` is the `SpatialData` object read from a store. With spatialdataR 1.0.0, `x` is a `SingleCellExperiment` with genes in rows and cells in columns. |
| panel | The genes measured on the section, as HGNC symbols: `rownames(x)`. |
| label | A cell-type name in `ref`'s label column, e.g. "Cancer Her2 SC". |
| call | The cell type a method assigned to one cell of `x`: one of `ref`'s labels, or "uncertain", "rejected" or "not fitted". |
| pathology annotation | Regions of the section outlined by a pathologist, e.g. as polygons on the H&E, each with a tissue class such as "invasive tumour" or "DCIS". |

### The two example sections

| Name | Section | Panel | References |
|---|---|---|---|
| HER2+ | 10x "Xenium FFPE Human Breast Cancer Rep1" (Janesick et al. 2023), 167,780 cells | 313 genes | 10x Flex (17 labels), Wu et al. 2021 major (9) and minor (29) |
| xenpanc | Xenium pancreatic ductal adenocarcinoma, 235,099 cells | 375 genes after control features are dropped | a 7-label PDAC reference |

### Relations used for markers

Relations are named by their CURIE in CL.

| Relation | CURIE | Direction of evidence |
|---|---|---|
| has plasma membrane part | RO:0002104 | positive |
| expresses | RO:0002292 | positive |
| has high plasma membrane amount | RO:0015015 | positive |
| has low plasma membrane amount | RO:0015016 | weakly negative |
| lacks plasma membrane part | CL:4030046 | negative |
| part of | BFO:0000050 | anatomical context, to UBERON |

### Derived concepts

| Term | Meaning |
|---|---|
| anchor term | The CL term a label is mapped to, e.g. "Mature Luminal" → CL:4033058 (luminal hormone-sensing cell of mammary gland). |
| candidate refinements | The CL descendants of an anchor term that fit the declared context. |
| context | What is declared about the specimen besides cell type: tissue (UBERON), disease (MONDO or a neoplastic ontology), and, per cell, whether it is neoplastic. |
| neoplastic flag | A per-cell column: neoplastic, not neoplastic, or unknown, with the source of the value. |
| marker table | For a set of CL terms and a panel: which panel genes are positive or negative markers of each term, through PR. |
| refinement | Replacing a call's anchor term by a more specific candidate refinement that the cell's counts support. |

## Context

Reference labels are bare names. They carry no definitions, no
hierarchy and no tissue, and labels from different references cannot
be matched except by hand. On the HER2+ section, for example:

- 10x Flex says "B Cells" for cells that Wu et al. call "Plasmablasts";
- Flex's "Stromal" and Wu's "CAFs" are related, but by an unstated
  relation.

Exploration of CL release 2026-06-08 (3,537 CL terms), through
ontoProc2 1.1.2:

- **Tissue context is well covered.**
  - 17 CL terms are entailed to be part of the mammary gland
    (UBERON:0001911). Among them are basal-myoepithelial cells,
    luminal epithelial cells, luminal hormone-sensing cells,
    luminal progenitors, luminal adaptive secretory precursors,
    fibroblasts of the mammary gland, and lactocytes.
  - 17 terms are entailed to be part of the pancreas
    (UBERON:0001264), e.g. ductal, acinar and stellate cells.
- **Marker relations are mostly immune.**
  - In all, CL links 591 terms to 297 PR proteins through 1,429 edges.
  - The genes most often linked are immune markers: ITGAM, CD4, CD8A,
    MS4A1, CD38, KIT, CD19, CD3E, IL7R and CD14. On the xenpanc panel,
    81 of 375 genes map to one of those PR terms (by PR exact synonym)
    and reach 277 CL terms through 586 edges.
  - The same count for the HER2+ panel has not yet been made.
  - About half of the marker edges reaching the xenpanc panel are
    "lacks plasma membrane part": negative markers.
- **Epithelial and stromal terms have few marker relations.**
  "Pancreatic ductal cell" has a location and a function but no PR
  marker. CL's 377 NS-Forest marker sets cover only lung, neocortex and
  retina.
- **Gene-to-protein mapping is indirect in `cl.db`.** Its PR terms carry
  no HGNC cross-reference. The gene symbol appears only as an exact
  synonym and inside the definition ("a translation product of the human
  CD19 gene").
- **Neoplastic cells are barely represented.**
  - CL has only "neoplastic cell" (CL:0001063) and "malignant cell"
    (CL:0001064), and no "cancer-associated fibroblast".
  - MONDO has the diseases: MONDO:0006244 HER2 positive breast
    carcinoma, MONDO:0006256 invasive breast carcinoma, MONDO:0005184
    pancreatic ductal adenocarcinoma.
  - NCIt has cell-level neoplastic terms that CL lacks: NCIT:C12922
    Neoplastic Cell, NCIT:C12917 Malignant Cell and NCIT:C168534
    Cancer-Associated Fibroblast.

### Ontology releases on hand

The table lists the cached copies; their release dates come from the
databases themselves. Semantic SQL's current builds are dated
2026-09-26. MONDO and NCIt were refreshed from them on 2026-12-24
through ontoProc2. ontoProc2 archived the previous copies, which were
then removed from the cache.

| Database | Release on hand | Compressed size at the source |
|---|---|---|
| `cl.db` | CL 2026-06-08 (fetched 2026-12-22 from the current build) | – |
| `pr.db` | PR 73.1 (fetched 2026-12-22 from the current build) | 729 MB |
| `mondo.db` | MONDO 2026-09-01 (refreshed 2026-12-24; was 2026-05-05) | 243 MB |
| `uberon.db` | UBERON 2025-12-04 | 195 MB |
| `ncit.db` | NCIt 2026-03-19 (26.02d; refreshed 2026-12-24; was 2025-08-06) | 550 MB |
| `hgnc.db` | not cached | 75 MB |

CL, PR, MONDO and NCIt come from the current builds. Only UBERON was
fetched before 2026-09-26, so a newer build exists. The CL terms needed
here already appear inside `cl.db` with their labels, so UBERON matters
only for anatomy that CL doesn't import.

## Decisions so far

Decided by Vince on 2026-12-24.

1. **Mapping labels to CL is reviewed by a person, helped by an app.**
   The package proposes anchor terms and candidate refinements; the
   reviewer accepts or changes them, and the app records the choices.
2. **Neoplastic cells get their own ontology.** We will look for a
   neoplastic tissue or cell ontology rather than force tumour cells
   into normal-tissue CL terms. NCIt and MONDO are the first
   candidates to evaluate.
3. **Refinement is optional.** Mapping labels to anchor terms is the
   base step. Refining calls below the anchor term is a separate,
   optional step, and the anchor term is always kept alongside a
   refinement.
4. **PR is used wherever feasible.** Markers are resolved through PR
   terms, with the gene-to-protein link taken from PR's own
   cross-references (via `pr.db`, with `hgnc.db` if needed) in
   preference to synonym matching in `cl.db`.
5. **The neoplastic flag may come from pathology or from the
   reference.**
   - Both a pathology annotation and a reference's own cancer labels
     (e.g. Wu's "Cancer Her2 SC", Flex's "Invasive Tumor" and "DCIS 1")
     are accepted sources.
   - Each value records its source.
6. **The review app is a Shiny app hosted in the package.**
7. **The HER2+ section is the first example.** Its three references
   (17, 9 and 29 labels) test anchor mapping and comparison across
   references at once.
8. **The ontology releases on hand are sufficient.**
   - Updates go through ontoProc2 when there is a specific reason.
   - NCIt and MONDO were refreshed on this basis on 2026-12-24, before
     evaluating them for Decision 2.

## Proposed design

All of it is within the constraints in `CLAUDE.md`:
- no new S4 classes; results are `colData` columns and plain
  `DataFrame`s;
- each exported function that changes an object calls `.step()`
  once, recording the ontology releases used;
- ontoProc2 and shiny go in Suggests, checked by `.needPkg()`.

### 1. Anchor terms for a reference's labels (base step)

- A per-label table: label, anchor CURIE, anchor label, neoplastic
  (yes/no/unknown, for Decision 5), reviewer, date, and the CL release.
  It is stored in `metadata(ref)` and carried into every fit made from
  `ref`.
- Tentative anchors for some Wu et al. minor labels show the three
  kinds of mapping. All identifiers were checked against CL 2026-06-08.

  **Kind 1: exact or near-exact.**

  | Wu label | Anchor CURIE | Anchor term |
  |---|---|---|
  | Mature Luminal | CL:4033058 | luminal hormone-sensing cell of mammary gland |
  | Luminal Progenitors | CL:0009116 | progenitor cell of mammary luminal epithelium |
  | Myoepithelial | CL:0002324 | basal-myoepithelial cell of mammary gland |
  | Plasmablasts | CL:0000980 | plasmablast |
  | B cells Memory | CL:0000787 | memory B cell |
  | T cells CD8+ | CL:0000625 | CD8-positive, alpha-beta T cell |
  | Macrophage | CL:0000235 | macrophage |

  **Kind 2: coarser than the label**, because CL has no
  cancer-associated fibroblast or "PVL" term.

  | Wu label | Anchor CURIE | Anchor term |
  |---|---|---|
  | CAFs myCAF-like | CL:0002555 | fibroblast of mammary gland (or CL:0000186, myofibroblast cell) |
  | PVL Immature | CL:4033054 | perivascular cell |

  NCIt has a term for the CAF labels: NCIT:C168534
  (Cancer-Associated Fibroblast). It could be recorded beside the CL
  anchor, so the CAF labels keep their tumour-stroma meaning while CL
  supplies the hierarchy (question 5).

  **Kind 3: neoplastic.** The anchor is the normal lineage, and
  `neoplastic` is yes.

  | Wu label | Anchor CURIE | Anchor term |
  |---|---|---|
  | Cancer Her2 SC | CL:0002327 | mammary gland epithelial cell |

- Each reference gets its own table. Comparing Flex, Wu major and Wu
  minor then works through these tables (section 8).

### 2. Context declared once per section

- Tissue as a UBERON term (mammary gland for HER2+) and disease as a
  MONDO term (MONDO:0006244), or a term from the neoplastic ontology
  chosen under Decision 2. Stored in `metadata(x)`.
- The neoplastic flag is a per-cell `colData` column, never a CL term
  chosen to stand for "tumour" (Decision 5). Its sources are:
  - **from the reference:** a call whose label is marked neoplastic in
    the anchor table;
  - **from pathology:** the cell's centroid lies in an annotated region
    of a neoplastic class.

  Both sources are kept, one column each, with a combined column whose
  rule is open (question 3).

### 3. Candidate refinements

For each anchor term, the candidates are its CL descendants that are
either part of the declared tissue or not tied to any tissue (most
immune types). They are found from `entailed_edge`.

### 4. Marker table through PR

- For the candidate terms and the panel: positive and negative markers,
  each with its relation, PR CURIE and panel gene.
- The gene–PR link comes from PR's cross-references (Decision 4).
  `cl.db` synonyms are a fallback, flagged as such.
- Panel genes with no PR term are reported, not dropped silently.

### 5. Optional refinement of calls (Decision 3)

- Within each call, test whether a cell's counts support one candidate
  refinement over the others. Examples:
  - T cell → CD4-positive or CD8-positive alpha-beta T cell, or
    regulatory T cell (FOXP3, IL2RA);
  - myeloid leukocyte → macrophage (CD68, CD163, CSF1R), monocyte (CD14),
    dendritic cell (ITGAX, CD1A) or mast cell (KIT).
- Score against what ambient RNA and segmentation spillover would give,
  using the existing `ambientGradedEnrichment()`, and on SPLIT-purified
  counts where available.
- Assign the most specific term the evidence supports. A cell without
  enough evidence keeps its anchor term.
- Output prefixed columns: the anchor term, the refined term, its depth
  below the anchor, and the supporting and contradicting genes.

### 6. Consistency checks

- **On the section:** calls contradicted by markers (e.g. a T-cell call
  with high MS4A1), and disagreement between the two neoplastic sources.
- **In the reference:** whether each label's own expression agrees with
  its anchor term's markers. This flags weak labels and shows which
  refinements a reference could support.

### 7. Review app (Decisions 1 and 6)

- **Form:** a Shiny app shipped in the package, under `inst/shiny/`,
  started by an exported function (e.g. `reviewAnchors(ref)`).
- **What it shows, for each label:**
  - the proposed anchor term with its definition and position in the
    hierarchy;
  - the candidate refinements;
  - the marker table restricted to the panel;
  - the reference's expression of those markers;
  - the neoplastic mark.
- **Output:** the anchor table of section 1, with reviewer and date.

### 8. Link to the multi-reference ADR

Once every reference's labels carry anchor terms, `compareCalls()` can
compare two fits at their nearest common CL ancestor instead of through
hand-written type maps. On HER2+ this would replace the hand-made
Flex→Wu map. Nesting between references (Wu major within Wu minor) can
then be read from the CL hierarchy, where the anchor terms nest.

## Consequences

- Every call has a definition and a place in a shared hierarchy, so
  calls from different references and methods can be compared.
- **Refinement reaches only part of the section.** It is limited to
  where the panel and CL both carry evidence: mainly the immune
  lineages.
- **Epithelial and stromal refinement needs other marker sources** (a
  reference atlas, published gene sets), with CL supplying the
  vocabulary.
- **Some labels map coarser than they are** (Kind 2 in section 1, e.g.
  CAF subtypes and PVL). The anchor table makes the loss explicit.
- **Downloads:** `pr.db` and `ncit.db` together are over 1 GB
  compressed. They are cached once by BiocFileCache, but this matters
  for tests and examples.
- **Recorded releases:** each step records the ontology releases it
  used.

## Limits

- **Protein vs RNA:** CL markers mostly describe surface protein, as
  seen in flow cytometry. RNA counts on a targeted panel are weaker
  evidence.
- **Negative markers:** "lacks" relations can rarely be confirmed from
  sparse counts; an absent transcript is weak evidence of absence.
- **Ambiguous synonyms:** synonym matching between gene symbols and PR
  terms can collide. Decision 4 exists to avoid relying on it.

## Open questions for review

1. **Where the anchor table lives:** per label in `metadata(ref)` (as
   proposed), or per reference cell as a `colData` column? The latter
   subsets with `ref` but repeats each value many times.
2. **Keeping reviews in git:** should the review app write a CSV, so
   that reviewed anchors can be kept and diffed under version control?
3. **Combining the neoplastic sources:** when pathology and the
   reference disagree for a cell, which wins? Or is the combined value
   "unknown" then?
4. **A pathology annotation for HER2+ Rep1:** is one available (e.g.
   from Janesick et al. or 10x), or must one be drawn on the H&E? If
   drawn, does the package need a tool for it?
5. **The neoplastic ontology:** is a cell-level ontology needed, or is a
   disease term plus the per-cell flag enough? NCIt and MONDO were
   refreshed for this evaluation on 2026-12-24 (Decision 8). A related
   choice: should an anchor table carry an optional NCIt term beside
   the CL anchor (e.g. NCIT:C168534 for the CAF labels)?
6. **Refinement evidence:**
   - what statistic and threshold count as "supported"?
   - should the threshold be fixed, or reported per cell and left to
     the user?
