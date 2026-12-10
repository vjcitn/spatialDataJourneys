# A PDAC section, typed and audited

Findings from one Xenium section of pancreatic ductal adenocarcinoma, and
the two QC procedures they motivated. The procedures are implemented in
this package as `panelQC()` and `ambientGradedEnrichment()`; this document
is the evidence behind them.

Two results stand. The section shows **immune exclusion**, with lymphoid
cells and a tertiary lymphoid structure sitting outside the tumour mass.
And **CEACAM8 is probe cross-reactivity with CEACAM6**, not a granulocyte
marker — a conclusion that took three reversals to reach, because an
apparent granulocyte population survived every cell-level test put to it
and was undone only by molecule-level evidence.

---

## 1. Sample and methods

### Data

One PDAC section, 235,099 segmented cells, 20,734,426 Q20 transcripts, read
from a `spatialdata` OME-Zarr store. Panel: Xenium Human Immuno-Oncology
Profiling Panel, 380 genes, of which 375 are shared with the reference.
Coordinates were used in their intrinsic space, which is already microns;
see the package vignette for why the transformation to `"global"` must not
be applied.

Control features comprise 0.277% of molecules: 41 NegControlCodeword
(median 327 counts), 20 NegControlProbe (331.5), 100 UnassignedCodeword
(318). That the three classes agree is itself a result — background is
decoding noise spread evenly across codewords rather than non-specific
probe binding to tissue. Control median 320, 95th percentile 773, maximum
1,287. **No gene fell below the control 95th percentile.** The weakest was
PDCD1 at 1,289, essentially at the control maximum.

### Reference and fit

Reference: a 3,000-cell geosketch of a PDAC atlas, `CellType1` labels,
`Endocrine` dropped (15 cells), leaving seven types. Counts were recovered
from the RNA `data` layer after establishing that `NormalizeData` had never
been run on it, so the layer was already on a count scale; 2.7% of values
are non-integer, as expected of an atlas with plate-based constituents, so
the fit ran with `require_int = FALSE`.

RCTD (Bioconductor fork) in doublet mode over 24 tiles of ~9,800 cells each
on a 6×4 equal-cell grid, `UMI_min` derived from the 2nd percentile of
depth, `ref_UMI_min = 25`, `ref_n_cells_min = 10`, two workers per tile.
Roughly 2.6 minutes per tile, 2.0 GB peak resident, ~75 minutes total.
Fitted `sigma` ranged 0.60–0.82 across tiles but was not captured per tile
(see Limitations).

SPLIT purification (`rctd_free_purify`) on the pooled result with
`DO_remove_residual_contamination = TRUE`, which is not the permissive
default and is justified below.

### Statistics

Three conventions matter for reading the results.

**Per-1000-counts normalisation.** Every between-group expression
comparison here is $\sum_{\text{group}} \text{counts}_g \big/ \sum_{\text{group}} \text{depth}$,
not a mean of per-cell values. This removes sequencing-depth differences
exactly. Comparing per-cell means instead reports a depth gradient as
biology, which is how the phantom population in §4 first appeared.

**Depth-controlled partial correlation.** Within epithelium-called cells,
Spearman correlation of `log1p` counts between two genes with total counts
partialled out. The uncontrolled version is confounded: raw CEACAM8–CEACAM6
is 0.810, but the EPCAM–CEACAM6 control is 0.678, so most of the apparent
association is depth.

**The localisation-gradient test.** For a suspect cell subset, per-gene
enrichment against a comparison set is correlated across all genes with
each gene's mean distance to the nearest nucleus. A strong positive
association means the subset consists of segmentation masks that
over-capture ambient material, and that its apparent markers are the
panel's leakiest genes rather than evidence of a cell population. This is
`ambientGradedEnrichment()`.

---

## 2. The fit

217,244 of 235,099 cells were fitted; 25,043 (11.5%) were rejected for
depth. Of those fitted: 177,915 singlet, 8,198 doublet_certain, 6,088
doublet_uncertain.

![Cell type composition](figures/fig1-composition.svg)

This is textbook desmoplastic PDAC — epithelium and fibroblast dominant,
myeloid-rich, T-cell-poor. All four marker checks pass: MS4A1 concentrates
in B.Cells 9.2× over the runner-up, EPCAM in Epithelium 23.7×, CD3E in
T.Cells 3.3×, IGHM in Plasma 2.0× over B.Cells.

Purification retained 79.8% of counts. Its effect on individual genes was
sharply bimodal rather than graded: **368 of 375 genes were preserved
exactly** (ratio 1.0) within their own cell type while their contamination
elsewhere went to zero — EPCAM in Fibroblast 0.465 → 0, EPCAM in Myeloid
0.339 → 0, IGHM in Epithelium 0.176 → 0 — and **7 genes were removed
entirely**: CCR4, IFNL1, ARG1, IL12B, IL4, IL5, CEACAM8. Nothing in
between.

The permissive setting was tested and rejected. With
`DO_remove_residual_contamination = FALSE`, purification does not clean
singlet cells at all (EPCAM in Fibroblast 0.465 → 0.465, unchanged to three
decimals); its apparent 9.4% removal comes entirely from doublets. Hence
the package default.

---

## 3. Immune exclusion

Composition splits sharply at x ≈ 5000 µm.

![Composition gradient](figures/fig2-composition-gradient.svg)

The lymphoid fraction is 2.7× higher in the left half while epithelium is
1.9× higher in the right. The left half also carries a tertiary lymphoid
structure signature: the genes with the highest molecule-assignment rates
in the whole panel are IGHM (0.946), MS4A1, CD79A, LIF, LTB, CXCL13, BANK1,
IL7R, CXCR4 and TNFRSF13C — a coherent B-cell-follicle module, and it sits
outside the tumour mass rather than within it.

This is the immune-exclusion phenotype, and in PDAC it is the common one.
It is reported here as a description of this section, not as a claim about
PDAC generally; see Limitations.

---

## 4. CEACAM8 is cross-reactivity with CEACAM6

CEACAM8 contributed 205,898 Q20 molecules, **25% of CEACAM6's 819,633**,
and was the single largest removal under purification (172,796 counts,
removed completely). Mapped spatially it forms one large contiguous region
with a straight boundary at x ≈ 5000.

Three explanations were ruled out before the fourth was established.

**Not sequencing depth.** Mean CEACAM8 per cell is 0.021 left and 1.056
right, a 51× difference, against a depth difference of 43.7 versus 72.7
(1.66×). Normalised, the gap is still 25×.

**Not neutrophils.** Regional log2 fold-change is 4.95 for CEACAM8 but
−0.42 for S100A9, 0.89 for CXCR2, 0.42 for MMP9, 0.86 for FCGR3A — no
coherent granulocyte module accompanies it. What does accompany it is the
rest of its own family: CEACAM6 at 5.12 and CEACAM1 at 4.02.

**Not decoding noise.** At 205,898 molecules it is 160× above the control
ceiling of 1,287, and spatially structured rather than uniform.

### The decisive evidence

If CEACAM8 molecules belonged to cells that segmentation had missed, they
would be positioned like other poorly-captured transcripts: far from
nuclei, rarely inside one. They are not.

![Molecule positioning](figures/fig3-molecule-positioning.svg)

CEACAM8 sits with CEACAM6 and EPCAM — if anything slightly *more*
nuclear-proximal than CEACAM6 — and nowhere near S100A9 and G0S2, which are
the genuinely diffuse genes in this panel. Correctly-decoded CEACAM8
codewords are landing at CEACAM6 mRNA locations, inside epithelial cells,
near epithelial nuclei. That is sequence cross-hybridisation, not codeword
confusion: the probe set is binding CEACAM6 message.

The depth-controlled correlations agree.

![Partial correlations](figures/fig4-partial-correlations.svg)

CEACAM8 tracks CEACAM6 at 2.6× the EPCAM–CEACAM6 co-expression baseline,
and *more closely than CEACAM1 does* — despite CEACAM8 being
granulocyte-restricted and CEACAM1 being epithelial. A contingency table
says the same: 87.7% of CEACAM8-positive cells are CEACAM6-positive, odds
ratio ≈ 22.

**Recommendation: drop CEACAM8 from this panel rather than filtering it,
and report the cross-reactivity upstream.** Three CEACAM family members in
one 380-plex is a homology trap. SPLIT's complete deletion of the gene was
the right outcome, reached for a reason not then understood: a gene whose
signal does not belong to the cells carrying it is never majority-weight in
any cell type.

---

## 5. The granulocyte population that was not there

6,361 cells were CEACAM8-positive but CEACAM6-negative — the residual after
the cross-reactivity explanation. They carried a coherent granulocyte
signature: S100A9 2.31×, CXCR2 2.15×, MMP9 2.25×, G0S2 3.26×, ITGAM 2.12×,
FCGR3A 1.50×, all per 1000 counts with depth divided out exactly, while
EPCAM *halved* to 0.48×. Six genes of one module moving together with an
epithelial marker moving the other way is what a real cell population looks
like.

![Count distribution](figures/fig6-count-distribution.svg)

Three readings were advanced and two were wrong. Single-count dominance
(90% of these cells carry exactly one CEACAM8 molecule) initially looked
like a misread signature, then like the RNA-poverty of real neutrophils —
it is consistent with both and settles nothing. Concentration in the right
half (91%) looked like residual artifact, then like tumour-associated
neutrophil biology — again consistent with both.

Stratifying by called cell type is what broke the tie, and it broke it the
opposite way to expectation.

![Stratified enrichment](figures/fig5-granulocyte-module.svg)

If real granulocytes were hiding in the Myeloid bin, that bin would show
the largest lift. It shows the smallest. The elevation is concentrated in
**epithelium-called** cells, EPCAM is diluted in *every* compartment
including fibroblast, and the absolute increments tell yet another story
from the ratios — S100A9 rises by +5.0 per 1000 in epithelium but **+7.6 in
myeloid**, which merely starts from a high baseline, and only +0.26 in
fibroblast.

And the whole pattern dissolves under the localisation-gradient test.
Across 299 genes with at least 5,000 molecules, per-gene enrichment in
these cells correlates with mean distance to nearest nucleus at
**ρ = 0.565** (Spearman). The cells are segmentation masks that
over-capture ambient material; S100A9 and G0S2 are simply the leakiest
genes in the panel, as the positioning figure above already showed. Their
elevation was never about cell identity.

*(No scatter is drawn for ρ = 0.565: the per-gene enrichment values behind
it were not retained, and a figure built from the summary statistic alone
would be a simulation rather than the data.)*

---

## 6. What the panel can support

Computed directly from the panel definition against PDAC biology: acinar
0 of 14 markers, islet 0 of 9, normal ductal 1 of 7 (SOX9 only), PDAC
epithelial 7 of 16, endothelial 3 (PLVAP, FLT1, SOX17 — no PECAM1, VWF or
CDH5), no keratins, no collagens, HLA-B the only MHC gene.

RCTD's own differential-expression selection independently ranked
Fibroblast (29 informative genes), Plasma (26) and Endothelium (34) lowest
of the seven types — matching the audit from the opposite direction. This
is what `auditPanelCoverage()` reproduces, and it should be run before
fitting: these types will still be called, because deconvolution assigns
every cell to something, but their abundances carry little information.

---

## 7. Limitations

**The reference has no granulocyte class.** This is the most important
caveat here and it bounds §5. Deconvolution could not have called
granulocytes, so their absence from the composition is not evidence of
their absence from the tissue. What the data support is the narrower claim
that *CEACAM8 is not evidence for them* and that the apparent granulocyte
module is a localisation artifact. Whether granulocytes are present in this
section remains open and would need a reference carrying the type — the
full atlas at `github.com/rmoffitt/scOh` rather than the 3,000-cell
geosketch used here, which also has only 16 plasma cells, no DC or NK
classes, and undifferentiated Myeloid.

**One section, no replication.** Every spatial statement — the gradient,
the TLS location, the regional CEACAM8 pattern — describes this section.
None is replicated, and the x ≈ 5000 boundary is a feature of this tissue's
geometry, not a general coordinate.

**Platform-effect heterogeneity is unquantified.** Fitted `sigma` ranged
0.60–0.82 across the 24 tiles, but values were not captured per tile
(stdout and stderr were interleaved in the run log), so regional variation
in the platform effect cannot be mapped. `rctdSplitTiled()` now captures
`sigma` per tile for exactly this reason.

**The cross-reactivity conclusion is inferential, not experimental.** It
rests on molecular positioning, abundance ratio and depth-controlled
correlation. Confirming it would need the probe sequences, or a tissue
expressing CEACAM8 without CEACAM6.

**The reference is multi-platform.** It mixes plate-based and
droplet-based constituents, which is why 2.7% of its values are
non-integer. Restricting to droplet-based studies would reduce platform
heterogeneity at the cost of reference size; this was not attempted.

**ρ = 0.565 establishes a gradient, not a complete explanation.** It says
most of the apparent enrichment tracks localisation. It does not exclude a
small genuine signal underneath, and no test here would detect one at that
scale.

---

## 8. Reproducing the figures

`make-figures.R` regenerates all six SVGs from base R alone, with no
plotting dependency. Every value it plots is a statistic computed in the
original analysis and is listed verbatim in that script's `DATA` section,
so the figures are auditable against the numbers in this document. Nothing
is simulated, smoothed or interpolated.

```
Rscript make-figures.R
```

The analysis itself is reproduced by the package pipeline — see
`vignettes/spatialDataJourneys.Rmd` for the sequence and `CLAUDE.md` for
the configuration and the expected cell counts.
