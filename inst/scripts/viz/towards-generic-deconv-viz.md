# Towards a generic view of cell-type calls and their evidence

A discussion note, not a design. The scripts in this directory show
RCTD's calls on one Xenium section and explain, transcript by transcript,
how each call was reached. This note separates what in them is specific
to RCTD from what would serve any method of cell-type deconvolution or
labelling, before any other method is taken on.

## What exists

- **Cell level.** `write_calls.R` writes 14 `rctd_*` columns into the
  SpatialData table with `writeTable()`: the call, RCTD's class, first and
  second types, their pair weights, the tile, and the full weights.
  Viewers colour each cell by call (confident types in colour; uncertain,
  rejected and not fitted in three greys) and explain the cell on hover.
- **Transcript level.** `section_tx.R` gives every transcript one of six
  roles (used; dropped by RCTD's DE filter; gene not in the reference;
  cell not fitted; no cell; below qv 20). For transcripts that were used,
  it gives the gene's profile value for the cell's first and second type,
  from that tile's platform-adjusted profiles. The hover turns these into
  a log2 ratio: which of the two types this transcript favours.
- **Display.** `section_view.py` places the 10x H&E with the 10x alignment
  file, colours the segmentation by call, and loads transcripts for the
  visible area when zoomed in. `txwindow.R` (plotly, Shiny) and
  `napari_view.py` do the same for one window.

The napari use is ordinary public API (multiscale image, labels, points,
a dock widget, a mouse-move callback). The work is in the glue: the
explanation, loading transcripts as the camera moves, H&E placement, and
workarounds for napari 0.10 and for `writeTable()`
(HelenaLC/spatialdataR#312).

## Three layers

### 1. Calls: any labelling method

Every method that labels cells can supply, per cell:

| Concept | RCTD source | Notes |
|---|---|---|
| label | `first_type` if confident | the colour |
| status | `spot_class` | confident / uncertain / rejected / not assigned |
| candidates | `first_type`, `second_type` | top k, ordered |
| scores | weights | weights, posteriors, correlations, distances |
| group | `tile` | any unit the method fitted separately, or none |

"Not assigned" covers several different things: a cell too small to fit,
a cell rejected by the method, a cell outside the method's scope. These
should stay distinct, as `not fitted` and `rejected` are now.

Stored in the table under a method prefix (`rctd_*`, `insitutype_*`,
...), several methods can sit in one store. A viewer chooses one prefix,
or two to show where the methods disagree.

### 2. Evidence: methods that score cells against expression profiles

RCTD, InSituType and similar methods compare a cell's counts with a
gene-by-type matrix of expected expression. For them, per group:

- the profile matrix the method actually used (for RCTD, after its
  platform-effect adjustment, not the reference means);
- the genes it actually used (RCTD's DE filter keeps a different subset
  in each tile);

and, per transcript, the six roles above, of which only "dropped by the
gene filter" is method-specific in name.

From these the comparison between the top two candidates is computed
the same way for every such method. Its meaning is not the same:

- Under a Poisson model, the log ratio is one transcript's contribution
  to the likelihood ratio. RCTD adds a lognormal noise term (sigma) that
  makes the real contribution smaller; the hover says so. Each method's
  noise model should be named in its explanation.
- Correlation-based (SingleR), embedding-based (scANVI, label transfer)
  and mapping methods (Tangram) have no per-transcript likelihood. They
  get layer 1 only. A per-transcript "evidence" for them would be
  invented, and it should not be shown.

Purification (SPLIT) is a different question, about which transcripts
are kept or reassigned, not which type was called. Its per-transcript
decision is a natural further role.

### 3. Display: independent of the method

Viewers would take a method prefix and an evidence bundle, not
hard-coded `rctd_*` columns. What the display needs is fixed:

- the segmentation, linked to the table (`region`, `instance_key`);
- the call columns of layer 1;
- optionally, the per-transcript layer 2 files, in the banded parquet
  layout of `section_tx.R`, which is not specific to RCTD;
- optionally, the H&E and its alignment.

## Fit with the package's design

- No new classes. An adapter per method (`evidenceFromRctd()`, ...)
  returns a plain list: per-cell columns, and, where applicable, profiles,
  used genes and groups.
- One generic function writes the per-cell columns into the section and
  records the step once with `.step()`.
- Method knowledge lives only in the adapters and in each method's
  explanation wording.
- No `set.seed()`; adapters only read results.

## What is in a store, and what is not

The cell-level calls fit in the table today. The evidence does not yet:

- profiles and used-gene lists are small and could go in the table's
  metadata, but whether `writeTable()` preserves it is untested;
- per-transcript roles belong in a points element, which spatialdataR
  cannot yet write.

Until then a viewer needs both the store and the method's saved result.

## Open questions

1. The column schema: names, types, and how k candidates and their scores
   are stored (fixed columns, or a matrix column as with the weights).
2. A common vocabulary for status across methods, and how much of each
   method's own classes to keep alongside it.
3. Whether profiles should be compared as the method used them (RCTD's
   platform-adjusted ones) or from the reference. The first explains the
   call; the second is comparable across methods.
4. How two methods are best compared on the section: disagreement maps,
   side by side, or per-cell switching.
5. Whether the viewers stay scripts here or the R side of layers 1 and 2
   becomes exported package functions.
6. Which second method to try first: InSituType tests layer 2 with
   another likelihood; SingleR or Seurat label transfer tests layer 1
   alone.
