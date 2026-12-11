# Findings from the PDAC section this package was built from

Not package documentation — the analytical results that motivated each
QC function. 235,099 cells, Xenium Human Immuno-Oncology Profiling Panel
(380 genes, 375 shared with the reference), one PDAC section.

## 1. Immune exclusion (the biological result)

Composition splits sharply at x ≈ 5000 µm:

|                | left (x\<5000) | right (x\>5000) |
|----------------|----------------|-----------------|
| B + Plasma + T | 30.8%          | 11.6%           |
| Epithelium     | 24.7%          | 46.6%           |

A tertiary-lymphoid-structure signature (IGHM, MS4A1, CD79A, LIF, LTB,
CXCL13, BANK1, IL7R, CXCR4, TNFRSF13C — the top molecule-assignment
rates in the panel) sits in the left, lymphoid-rich half, i.e. outside
the tumour mass. Global composition is textbook desmoplastic PDAC:
myeloid-rich, T-cell-poor. All four marker checks pass (MS4A1→B.Cells
9.2x, EPCAM→Epithelium 23.7x, CD3E→T.Cells 3.3x, IGHM→Plasma 2.0x over
B.Cells).

## 2. CEACAM8 is probe cross-reactivity with CEACAM6

205,898 Q20 molecules, 25% of CEACAM6’s 819,633. **Not decoding noise**:
160x above the control ceiling (control median 320, 95th pct 773, max
1,287) and spatially structured, with a straight boundary at x ≈ 5000.

The decisive evidence is molecular positioning. Nuclear overlap and mean
distance to nearest nucleus:

|             | in_nuc    | mean_nd  |
|-------------|-----------|----------|
| EPCAM       | 0.339     | 2.16     |
| CEACAM6     | 0.302     | 2.67     |
| **CEACAM8** | **0.311** | **2.38** |
| S100A9      | 0.269     | 2.99     |
| G0S2        | 0.270     | 3.17     |

CEACAM8 molecules sit exactly where epithelial transcripts sit — if
anything more nuclear-proximal than CEACAM6 — and nothing like the
diffuse genes. Correct codewords at CEACAM6 mRNA locations: sequence
cross-hybridization, not codeword confusion. Supporting:
depth-controlled partial correlation within epithelium C8–C6 0.652 vs
EPCAM–C6 0.246 and C1–C6 0.579; 87.7% of CEACAM8+ cells are CEACAM6+ (OR
≈ 22).

**Action: drop CEACAM8 from this panel, do not filter it.** Worth
reporting to 10x — three CEACAM family members in one 380-plex is a
homology trap. SPLIT deleting it entirely was correct, for a reason not
then understood.

## 3. There are no granulocytes here — and how that was nearly missed

6,361 CEACAM8+/CEACAM6− cells showed a coherent granulocyte module,
elevated 2.1–3.3x across S100A9, CXCR2, MMP9, G0S2, ITGAM, FCGR3A with
sequencing depth divided out exactly, while EPCAM halved. That looked
like a real population three separate times, under three different
readings.

It was not. Enrichment in those cells tracks per-gene mean distance to
nucleus across the whole panel: **rho = 0.565 over 299 genes.** They are
masks that over-capture ambient material, and their “markers” are the
panel’s leakiest genes. S100A9 and G0S2 have the worst localisation in
the panel; they were never reporting cell identity.

The two generalisable lessons, now both functions:

- [`panelQC()`](https://github.com/vjcitn/spatialDataJourneys/reference/panelQC.md)
  — per-gene `mean_nd` would have flagged S100A9 and G0S2 as unreliable
  before any cell-level reasoning. Run it first.
- [`ambientGradedEnrichment()`](https://github.com/vjcitn/spatialDataJourneys/reference/ambientGradedEnrichment.md)
  — the rho test, applicable to any suspicious cell subset.
  Per-1000-counts normalisation is essential; per-cell means report a
  depth gradient as biology.

Also: controls agreeing across classes (NegControlCodeword 41 features /
median 327, NegControlProbe 20 / 331.5, UnassignedCodeword 100 / 318)
means background is decoding noise spread evenly across codewords, not
sticky tissue. Zero genes fell below the control 95th percentile.
Weakest real gene: PDCD1 at 1,289, essentially at the control maximum —
assignment rate 0.724 against background 0.65 and signal 0.90, so
marginal at best.

## 4. Panel audit against PDAC biology

Computed from the panel file: acinar 0/14 markers, islet 0/9, normal
ductal 1/7 (SOX9 only), PDAC epithelial 7/16, endothelial 3
(PLVAP/FLT1/SOX17, no PECAM1/VWF/CDH5), no keratins, no collagens, HLA-B
the only MHC gene. RCTD’s own DE selection independently ranked
Fibroblast (29 genes), Plasma (26) and Endothelium (34) lowest —
matching the audit. This is what
[`auditPanelCoverage()`](https://github.com/vjcitn/spatialDataJourneys/reference/auditPanelCoverage.md)
reproduces.
