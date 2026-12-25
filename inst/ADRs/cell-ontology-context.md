# ADR: Cell Ontology terms, context and marker evidence for cell-type calls

- **Status:** Proposed. Eleven directions were decided by Vince on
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
  - CL terms cite 297 PR terms as markers. The panel genes most often
    linked are PTPRC, ITGAM, CD4, CD8A, KIT, MS4A1, CD19, NCAM1, CD3E
    and IL7R.
  - More than half of the marker relations that reach either panel are
    negative ("lacks plasma membrane part"). Counts per panel are in
    "Panel genes, PR and CL" below.
- **Epithelial and stromal terms have few marker relations.**
  "Pancreatic ductal cell" has a location and a function but no PR
  marker. CL's 377 NS-Forest marker sets cover only lung, neocortex and
  retina.
- **Gene-to-protein mapping is indirect in `cl.db`.** Its PR terms carry
  no HGNC cross-reference. The gene symbol appears only as an exact
  synonym and inside the definition ("a translation product of the human
  CD19 gene"). `pr.db` has the direct link (below).
- **Neoplastic cells are barely represented.**
  - CL has only "neoplastic cell" (CL:0001063) and "malignant cell"
    (CL:0001064), and no "cancer-associated fibroblast".
  - MONDO has the diseases: MONDO:0006244 HER2 positive breast
    carcinoma, MONDO:0006256 invasive breast carcinoma, MONDO:0005184
    pancreatic ductal adenocarcinoma.
  - NCIt has cell-level neoplastic terms that CL lacks: NCIT:C12922
    Neoplastic Cell, NCIT:C12917 Malignant Cell and NCIT:C168534
    Cancer-Associated Fibroblast.

### Panel genes, PR and CL

Computed on 2026-12-24 by `inst/scripts/ontology/panel_pr_cl.R` (CL
2026-06-08, PR 73.1). The HER2+ anchors used are in
`inst/scripts/ontology/her2_anchors.csv`.

**The chain from a panel gene to CL**, following Decision 4:
1. The panel symbol is an HGNC gene class in `pr.db`, labelled e.g.
   "CD19 (human)".
2. `obo:pr#has_gene_template` links that class to the human PR protein
   (PR:P15391).
3. `rdfs:subClassOf` leads to the gene-level PR term (PR:000001002,
   "CD19 molecule"), the one CL cites.

**Coverage of the mapping:**
- 20,137 HGNC genes have a human PR term in `pr.db`; 18,943 of them
  reach a gene-level term.
- Of the 297 PR terms CL cites, 278 resolve to exactly one gene and
  none to more than one.
- The 19 that don't resolve are complexes ("T cell receptor co-receptor
  CD8"), families ("chemokine receptor") and proteins with no human
  form (e.g. lymphocyte antigen 6G).
- **Compared with synonym matching:** the mapping finds every marker
  gene that exact-synonym matching in `cl.db` finds. It adds RORC,
  PDGFRA, LUM and KLRB1 on both panels, and ENTPD1 and ITGA1 on
  xenpanc.
- **Retired symbols:** 8 HER2+ symbols are not found: FAM49A, QARS,
  LARS, WARS, KARS, NARS, C15orf48 and NDUFA4L2.
  - The panel uses retired names. The current names (CYRIB, QARS1,
    LARS1, WARS1, KARS1, NARS1) are in `pr.db`.
  - NMES1 (for C15orf48) has no human PR term, and NDUFA4L2 has only a
    mouse one.
  - None of the eight is a CL marker under its current name, so the
    counts below are unaffected.
  - A systematic fix needs HGNC's previous symbols, from `hgnc.db`.

**Per panel:**

| | HER2+ | xenpanc |
|---|---|---|
| Panel genes | 313 | 375 |
| Found as HGNC symbols in `pr.db` | 305 | 375 |
| Genes that are CL markers | 56 | 80 |
| Marker relations (CL term → panel gene) | 580 | 666 |
| ...positive | 272 | 311 |
| ...negative | 308 | 355 |
| CL terms with a panel marker | 285 | 309 |
| Tissue CL terms (mammary gland; pancreas) | 17 | 17 |
| ...with a panel marker | 1 (luminal hormone-sensing cell: ESR1) | 0 |

**Panel markers of the tentative HER2+ anchors,** counting markers
inherited from CL ancestors (`entailed_edge`):

| Anchor term | Positive | Negative |
|---|---|---|
| luminal hormone-sensing cell of mammary gland | ESR1 | – |
| plasmablast | CD19, CD27 | CD3E, MS4A1 |
| memory B cell | CD19, MS4A1 | CD3E |
| naive B cell | CD19, MS4A1 | CD27, CD3E |
| CD4-positive, alpha-beta T cell | CD4 | – |
| CD8-positive, alpha-beta T cell | CD8A, CD8B | CD4 |
| mast cell (Flex "Mast Cells") | FCER1A, KIT | IL3RA |
| natural killer cell | – | CD14, CD19, CD3E, MS4A1 |
| dendritic cell | – | CD19, CD3E, MS4A1, NCAM1 |

These anchors have no panel marker at all:
- luminal progenitor, basal-myoepithelial and mammary gland epithelial
  cell;
- fibroblast of mammary gland, perivascular cell and pericyte;
- mature NK T cell, macrophage and monocyte;
- endothelial cell.

**Why the broad types are empty.** CL defines T cell, macrophage and
endothelial cell by developmental origin and function, not by
proteins. Their protein markers sit on subtypes, such as CD4 and CD8
on αβ T cells. CL also has marker relations to GO cellular components
(next subsection).

**What follows for this ADR:**
- PR-based refinement (section 5) is realistic only for lymphocytes and
  mast cells: B-cell states, CD4 vs CD8, plasmablast vs B cell.
- Myeloid, epithelial, stromal and endothelial refinement needs marker
  sources outside CL.
- Negative relations outnumber positive ones, so how to use them on
  sparse counts (see Limits) matters more than first thought.

### GO complexes as markers

Explored on 2026-12-24 (Decision 9). The scratch scripts are not in the
repository.

**Method:**
- **The relations:** CL has 165 marker relations (the predicates in
  Terms and symbols) to 53 GO cellular-component terms.
- **Complexes kept:** only 18 of the terms are protein complexes
  (descendants of GO:0032991, protein-containing complex), carrying 93
  relations. The other 35 are organelles and structures (nucleolus,
  azurophil granule, microvillus, cilium) and cannot sensibly become
  gene markers.
- **Genes per complex:** each complex was resolved to the human genes
  annotated to it or to its sub-complexes, from `org.Hs.eg.db` 3.24.6
  (GO annotations of 2026-10-19). Electronic-only (IEA) and no-data
  (ND) evidence were excluded.

**Gains.** The T cell receptor complex brings CD3D, CD3E, CD3G, CD247
and TRAC, and the B cell receptor complex CD79A and CD79B. None of
these came through PR. With markers inherited from ancestors, the HER2+
anchors gain:

| Anchor term | Through PR | Added through GO complexes |
|---|---|---|
| CD4-positive, alpha-beta T cell | CD4 | CD3D, CD3E, CD3G, CD247, TRAC, CD8A, CD8B |
| CD8-positive, alpha-beta T cell | CD8A, CD8B | CD3D, CD3E, CD3G, CD247, TRAC, CD4 |
| mature NK T cell | – | the same T cell receptor set |
| naive B cell | CD19, MS4A1 | CD79A, CD79B, PIGR |

Across CL, GO complexes give 34 terms a HER2+ panel marker (13 with no
PR marker) and 72 a xenpanc marker (31 with no PR marker). Broad
"T cell" still has none: the complex relations sit on αβ T cells and
below.

**Problems:**
1. **Members are not all markers.** GO annotates co-receptors and
   signalling partners to the T cell receptor complex:
   - CD4 becomes a positive marker of CD8 T cells and the reverse,
     erasing the one distinction PR gave;
   - on xenpanc, SYK and CEACAM1 come in the same way;
   - PIGR, the epithelial poly-Ig receptor, arrives through
     "immunoglobulin complex".
2. **General complexes pull in too much.** Where CL cites "immunoglobulin
   complex" or "MHC protein complex", every isotype or class comes along.
   Naive B cells get the IgG genes on xenpanc, and HLA-B (class I) arrives
   with MHC class II.
3. **Negative relations become wrong in RNA.**
   - CL says a plasma cell lacks surface immunoglobulin and MHC class
     II. Resolved to genes, IGHG1–4, IGKC, JCHAIN, CD79A/B and CD74
     become negative markers of plasma cells.
   - Those genes are among plasma cells' most abundant transcripts:
     membrane and secreted immunoglobulin come from the same genes, and
     a panel cannot tell them apart.

**Restrictions this suggests:**
- positive relations only;
- each complex resolved to its core subunits from a curated source,
  not to every gene annotated beneath it;
- markers obtained this way flagged in the marker table as "via GO
  complex".

Even this route needs curation from outside the ontologies before it
gives RNA markers, which supports Decision 10.

### ComplexPortal as the source of core subunits

ComplexPortal (EBI) curates complexes with their subunits, and annotates
each complex with GO terms. Tested on 2026-12-24 with the human file
(`complextab/9606.tsv`, release 2026-10-17, 2,533 complexes):
- **Mapping:** a CL-cited GO complex was matched to every ComplexPortal
  complex annotated to that term or one of its GO descendants.
- **Subunits to genes:** subunits are UniProt accessions. They were
  mapped to HGNC symbols through the human PR terms in `pr.db`, whose
  ids are UniProt accessions; 3,658 of 3,749 map.

The 18 CL-cited complexes fall into three groups:

| Group | Cited GO complexes | ComplexPortal subunits on the panels |
|---|---|---|
| Fixed | T cell receptor; αβ TCR; γδ TCR | HER2+: CD247, CD3D, CD3E, CD3G, TRAC. xenpanc: CD247, CD3D, CD3E |
| Unchanged | immunoglobulin complex and the IgG, IgA, IgM, IgD and IgE complexes | xenpanc: IGHG1–4, IGHM, IGKC, IGLC3. HER2+: none |
| Lost | B cell receptor; pre-BCR; pre-TCR; MHC class II; Fc-gamma receptor III | none: ComplexPortal has no human complex annotated to these terms |

- **Fixed (problem 1).**
  - ComplexPortal's four T cell receptor complexes contain only the
    receptor chains and the CD3/CD247 signalling module.
  - CD4, CD8A, CD8B, SYK, CEACAM1 and TRAT1 drop out, so CD4 and CD8
    again separate the two αβ T cell subsets.
- **Unchanged (problems 2 and 3).**
  - Its immunoglobulin complexes are heavy- and light-chain constant
    regions, one entry per isotype and light chain. PIGR and JCHAIN
    drop out.
  - "Immunoglobulin complex" still brings every isotype.
  - Membrane and secreted forms are not separated, so the plasma-cell
    negatives are as wrong as before.
  - "MHC protein complex" resolves to class I only (HLA-A/B/C/E/F/G with
    B2M), which is still the wrong class for CL's MHC class II
    relations.
- **Lost.**
  - CD79A and CD79B came only through GO's B cell receptor
    annotations. ComplexPortal has no human BCR, so naive B cells lose
    them.
  - Likewise for CD247, FCER1G and FCGR3A from the Fc-gamma receptor
    III complex.

**Net effect.** ComplexPortal is a good source of core subunits where it
has the complex. Its coverage of these immune receptor complexes is
partial. The T cell receptor complex is the one case where it adds a
correct, specific marker set to the PR markers: CD3D, CD3E, CD3G,
CD247, TRAC.

### The rule adopted (Decision 11)

Each CL-cited GO complex is resolved to genes as follows:
1. ComplexPortal's subunits, where ComplexPortal has a human complex
   annotated to the term or to one of its GO descendants;
2. GO annotations otherwise (`org.Hs.eg.db`, IEA and ND excluded).

Two restrictions apply:
- positive relations only;
- for each CL term, only the most specific cited complexes. A cited
  complex is dropped when another complex cited for the same term is
  its GO descendant.

The second restriction is needed because entailment adds GO ancestors.
A relation to "MHC class II protein complex" entails one to "MHC
protein complex", which ComplexPortal resolves to class I. Likewise
IgM entails "immunoglobulin complex", and with it every isotype.
Dropping the ancestors cut the anchors' 24 entailed positive relations
to 13.

Sources by complex:
- ComplexPortal (11): the T cell receptor, αβ and γδ TCR; the
  immunoglobulin complex and its IgG, IgA, IgM, IgD and IgE
  sub-complexes; MHC protein complex; SNARE; pore complex.
- GO (7): MHC class II, B cell receptor, Fc-gamma receptor III, pre-BCR,
  pre-TCR, glomerular endothelium fenestra. Pre-BCR and pre-TCR have no
  genes in either source.

Markers gained by the anchors (ancestors' relations included):

| Anchor term | HER2+ | xenpanc |
|---|---|---|
| CD4-positive, alpha-beta T cell | CD247, CD3D, CD3E, CD3G, TRAC | CD247, CD3D, CD3E |
| CD8-positive, alpha-beta T cell | CD247, CD3D, CD3E, CD3G, TRAC | CD247, CD3D, CD3E |
| mature NK T cell | CD247, CD3D, CD3E, CD3G, TRAC | CD247, CD3D, CD3E |
| naive B cell | – | IGHM, IGKC, IGLC3 (IgM and IgD) |
| memory B cell | – | CD74 (MHC class II, from GO) |
| dendritic cell | – | CD74 (MHC class II, from GO) |

Across CL, 13 terms gain a HER2+ panel marker (8 with no PR marker) and
47 a xenpanc marker (20 with no PR marker).

Against the problems found with GO alone:
1. CD4/CD8 crossover, SYK, CEACAM1 and PIGR: gone.
2. Every isotype and HLA-B: gone. Naive B keeps IgM and IgD, the
   classes CL cites for it.
3. Inverted plasma-cell negatives: gone, since negatives are not used.

**Loss.** CD79A and CD79B no longer reach naive B cells. CL cites the
immunoglobulin complex for B cells, not the B cell receptor complex
(that is cited only as absent, on small pre-B-II cells). GO annotates
CD79A/B to the immunoglobulin complex, but ComplexPortal's
immunoglobulin complexes are constant regions only. CD79A/B are
therefore a case for the outside marker resource (Decision 10).

The scratch scripts for this analysis are not in the repository.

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
9. **GO is worth exploring.** CL's relations to GO complexes, resolved
   to genes through GO annotations, may supply markers for the broad
   types that have no PR markers (see "Panel genes, PR and CL").
10. **Cell-surface marker evidence will come from outside the
    ontologies.** The panel results make it unlikely that CL and PR
    will supply enough surface markers. The ontologies supply the
    vocabulary and hierarchy, and another resource the markers.
    Choosing that resource is open (question 8).
11. **GO complexes resolve through ComplexPortal where available, GO
    otherwise.** Positive relations only, the most specific cited
    complex for each CL term, and each marker flagged with its source
    (ComplexPortal or GO). The analysis behind this is in "The rule
    adopted (Decision 11)".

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
- `inst/scripts/ontology/panel_pr_cl.R` implements this table as a
  standalone script. Its results are in "Panel genes, PR and CL".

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
7. **Widening marker sources within the ontologies:**
   - should `hgnc.db` be fetched (75 MB), so retired panel symbols map
     through HGNC's previous symbols?
   - (Resolution of CL's relations to GO complexes was settled by
     Decision 11.)
8. **The marker resource outside the ontologies (Decision 10):** which
   one? Candidates include published marker databases, the references'
   own differential expression, and a fuller atlas (the scOh PDAC atlas
   for xenpanc). How are its cell types tied to CL anchor terms?
