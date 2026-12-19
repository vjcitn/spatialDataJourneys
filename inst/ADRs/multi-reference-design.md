# ADR: Multi-reference exploration of one section

- **Status:** Proposed. A draft for review; nothing here is decided yet.
- **Date:** 2026-12-19
- **Related:** `inst/scripts/viz/towards-generic-deconv-viz.md` (the
  three layers: calls, evidence, display) and the design constraints in
  `CLAUDE.md`.

## Context

One Xenium section was fitted with RCTD (doublet mode, the same tiling and
parameters) against three references:

| Fit | Reference | Types | Fitted | Singlet | Rejected |
|---|---|---|---|---|---|
| `flex` | 10x Flex, same tissue block (Janesick et al. 2023, PMID 38114474) | 17 | 163,855 | 104,851 | 24,273 |
| `wu` | Wu et al. 2021 `celltype_major` (PMID 34493872) | 9 | 163,941 | 93,384 | 2,111 |
| `wu_minor` | Wu et al. 2021 `celltype_minor`, same cells as `wu` | 29 | 163,995 | 46,837 | 41,356 |

The section is 10x "Xenium FFPE Human Breast Cancer Rep1", with 313
genes and 167,780 cells. The comparison so far was done with
one-off scripts outside the package:

- Flex and Wu agree on 86.8% of cells when mapped onto Wu's 9 types.
- Against 10x's supervised labels, Flex scores 89.7%, Wu 87.2% and Wu
  minor collapsed to major 75.5%, on the same 104,769 cells.
- Each fit also shows systematic differences that agreement rates hide,
  e.g. Flex "B Cells" that Wu calls plasmablasts.

The package can make each fit. It has nothing for holding several fits
of one section, comparing them, or judging which one describes the data
better.

## The guiding analogy: a series of regression models

A reference is a model specification. RCTD models a cell's counts as
its total count times a mixture of the reference's type profiles, plus
a platform effect and lognormal noise. The type profiles play the role
of covariates; the per-cell weights, of coefficients. Examining several
references is then like examining a series of regression models fitted
to the same response (the section's counts).

### Nested pairs

`wu` and `wu_minor` come from the same cells. A major type's mean
profile is a cell-weighted average of its minor types' profiles. Every
mixture of major profiles is therefore also a mixture of minor profiles:
in principle `wu` is nested in `wu_minor`, which adds 20 "covariates".
`collapseCalls()` (below) maps the larger model's answer onto the
smaller one's terms.

RCTD as run breaks the nesting in several ways. Any principled
nested comparison has to undo or control each of them:

- **Doublet mode allows at most two types per cell.** A major type
  can need up to 8 minor types to represent, so the restricted
  `wu_minor` model cannot express everything `wu` can. In full mode
  the nesting would hold.
- **The platform-effect adjustment is estimated per fit and per
  tile.** The two models are not using the same profiles.
- **The differential-expression gene filter is applied per fit and
  per tile.** The response itself differs: different genes enter the
  likelihood.
- **Sigma (the noise scale) is estimated per fit.**
- **`ref_n_cells_max` subsamples each type at random.** The profiles
  carry sampling noise of their own.

### Non-nested pairs

`flex` against `wu` or `wu_minor`. The references differ in platform,
patients, annotation and type count. No mapping makes one a special
case of the other. Comparisons need criteria that do not assume nesting,
the same way AIC or cross-validation are used for non-nested regressions.

## Goodness of fit: what exists, what does not

### Available in every result today

Per cell:

- `rctd_min_score` and `rctd_singlet_score`: RCTD's negative
  log-likelihood under the best pair and the best single type;
- `rctd_conv_*`: convergence flags;
- `spot_class`.

Per tile, in `metadata(result)$rctd_tiles`:

- sigma (in the log);
- the genes used (`gene_list_reg`);
- the platform-adjusted profiles (`cell_type_info`).

Per fit:

- the reject rate;
- SPLIT's retained-count fraction.

Summing `rctd_min_score` over fitted cells gives these values
(lower is better):

| Fit | Sum of `rctd_min_score` | Median per cell |
|---|---|---|
| `flex` (17 types) | 2.69e7 | 159 |
| `wu` (9 types) | 2.93e7 | 172 |
| `wu_minor` (29 types) | 3.10e7 | 182 |

**These are not comparable.** They are evaluated on different gene
sets with different sigmas and profiles. Read as a nested
comparison, `wu_minor` scoring worse than `wu` is impossible. That
is the symptom: there is no global measure of fit yet.

### Candidates

None is implemented yet.

1. **Common-evaluation likelihood.** Re-score every fit on one gene
   set: the intersection of the genes each fit used, or the whole panel.
   Use one noise model: Poisson, or Poisson-lognormal with a fixed sigma.
   Each fit keeps its own weights and its own platform-adjusted
   profiles. The result is a deviance per cell, summable per tile,
   region or section. This allows likelihood-ratio-style comparison of
   nested pairs and a common scale for all pairs.
2. **Complexity penalties.** These are AIC/BIC analogues. The number of
   parameters is not obvious. In doublet mode a cell has one free
   weight plus a choice among K(K-1)/2 pairs; in full mode, K - 1
   weights. The candidate set grows with K, and that needs a penalty of
   its own.
3. **Held-out genes.** Fit with a random half of the genes and score
   the predicted expression of the other half. This needs no parameter
   count and suits non-nested pairs. It costs a refit per split, about
   1–4 h per fit at present.
4. **Residual diagnostics.** These are the analogue of residual plots:
   - per-gene residuals (genes a reference cannot explain, for example
     a type it lacks);
   - spatial autocorrelation of residuals (structure the model misses);
   - residuals by morphology (nucleus area, region).
5. **Stability.** RCTD is not deterministic: in xenpanc, unseeded reruns
   changed 389 of about 217,000 fitted cells. Any difference between fits
   should be judged against this rerun noise floor.
6. **External agreement.** This means agreement with labels from
   another source, such as 10x's annotation or a pathologist's regions.
   It measures validity, not fit, and is often circular: 10x
   transferred its labels from the Flex data. Report it, but don't
   call it fit.

Fit need not be global. A reference may describe the tumour better and
the stroma worse. Every measure above should be reported per cell and
summarised per type, tile and region, as well as for the whole section.

## Proposed design

All of it within the constraints in `CLAUDE.md`: no new S4 classes, one
provenance mechanism, weights in a `colData` matrix column, no
`set.seed()` in package code.

### Representation: one section, several fits

- **Starting point.** Begin from `table(sd)` and add each fit's
  per-cell columns under a prefix named for the fit:
  - `<fit>_call`, `<fit>_class`, `<fit>_first`, `<fit>_second`,
    `<fit>_w_first`, `<fit>_w_second`, `<fit>_tile`;
  - the full weights as one matrix column, `<fit>_weights`;
  - later, the per-cell fit measures above (`<fit>_score`, …).
- **Cells a fit does not cover** get `not fitted`. This status stays
  distinct from `rejected` and `uncertain`.
- **Fit schema table.** `metadata(x)$calls` holds one row per fit:
  name, method, reference label and label column, type levels, and,
  optionally, the fit it is nested in plus the mapping from its types
  to that fit's types. The table says what the columns mean; history
  stays in `journey`, which gets one `.step()` per fit added.

### Functions (exported)

**Calls (layer 1, any labelling method):**

| Function | Role |
|---|---|
| `addCalls(x, result, name)` | RCTD adapter: result to prefixed columns. Checks the result belongs to `x` (cell names, coordinates). |
| `addLabels(x, labels, name)` | External labels without scores. Layer 1 only. |
| `fits(x)` | Lists the fits with their schema rows. |
| `collapseCalls(x, name, map, as)` | Regroups a fit's types. Wu minor to major is a nested map; Flex onto Wu's 9 types is a non-nested approximation. Adds a new fit. |
| `compareCalls(x, a, b, cells = c("assigned", "singlet_both", "all"))` | Confusion table, overall and per-type agreement. Generalizes the one-off scripts. |
| `disagreement(x, a, b)` | Per-cell column: agree, differ, or one side unassigned. |

**Fit (to be designed; see Candidates):**

| Function | Role |
|---|---|
| `fitScores(x, names, genes, noise)` | Common-evaluation deviance per cell, with summaries by type, tile and region. |
| `compareFits(x, a, b)` | Nested or non-nested comparison on that common scale. |

**Display support:**

| Function | Role |
|---|---|
| `callPalette(x, name, groups)` | Colours for a fit, shaded by group when there are many types (the Wu minor palette is shaded by major type). Writes the viewer's JSON. |
| `transcriptRoles(x, name, store, dir)` | Per-transcript roles for one fit (now `section_tx.R`), into `dir/<fit>/`. |
| `writeCalls(x, store, names)` | `writeTable()` with the workarounds for HelenaLC/spatialdataR#312. Column names restricted to letters, digits, `_`, `.`. |

`arrow` and devel spatialdataR stay in Suggests, checked by `.needPkg()`.

### Viewer

The viewer stays a script in `inst/scripts/viz/`; a thin R launcher
sets its environment variables. `section_view.py` gains:

- a fit selector that recolours cells and switches the evidence
  directory;
- a disagreement mode for two fits;
- a deviance (fit) colouring once `fitScores()` exists;
- hover text listing the cell's call under every fit.

`.tx_explain()` in `txwindow.R` changes with it, as now.

### Data

- **Type maps** (Flex onto Wu's 9 types; Wu minor onto Wu major) go
  in `inst/extdata/` as CSVs with their sources.
- **A getter** for the HER2+ fits, published on OSN like
  `xenpancResult()`, if approved.
- **The store** is not republished. Its recipe, from 10x's public output
  files, goes in `inst/scripts/`.

## Consequences

- One object answers "what did each reference say about this cell",
  and subsetting it subsets every fit together.
- The one-off comparison scripts become package functions with tests.
- The width of `colData` grows with fits × types: 55 weight columns for
  the three fits here, as matrix columns, so the number of names
  stays manageable.
- Without a common-evaluation measure, the package can describe how
  fits differ but not say which fits better. Leaving it out would
  make the regression analogy only half true.

## Open questions for review

1. **Column prefix.** The fit name alone (`wu_minor_call`), or method
   plus fit (`rctd_wu_minor_call`)? This is open question 1 of the
   viz note.
2. **Schema table.** Is `metadata(x)$calls` acceptable under the
   one-provenance-mechanism rule? It describes, it does not record
   history.
3. **External labels.** Are 10x's or a pathologist's labels
   first-class fits (`addLabels`) or a separate kind of thing?
4. **Fit measure.** Which first: common-evaluation likelihood (cheap,
   uses saved results) or held-out genes (costly, assumption-light)?
   Which noise model: Poisson, or RCTD's with a fixed sigma?
5. **Nesting.** Should nested comparisons refit in full mode, or with a
   shared gene set and sigma, so that the nesting actually holds? Or
   should the ADR accept approximate nesting and say so?
6. **Unit of comparison.** Is a section-level verdict meaningful, or
   should the package favour per-region model choice (a reference per
   tissue compartment)?
7. **Scope.** Several references with one method (this ADR's case)
   versus several methods. Do both use the same schema?
8. **Publishing.** Should the HER2+ results go on OSN?
