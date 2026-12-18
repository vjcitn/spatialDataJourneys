## Reading the hovers

Each window shows every transcript decoded inside it, as a dot at the
position Xenium recorded, over the cell outlines (filled by the cell's call)
and nucleus outlines. Hovering a dot says how that one transcript entered
RCTD's call for the cell it was assigned to. Hovering a cell says what RCTD
concluded about the cell.

### The first lines: what the transcript is

- **Gene and `qv`.** `qv` is Xenium's decoding quality (Phred-scaled). Xenium
  counts only transcripts with `qv` ≥ 20 in the cell-by-gene matrix.
- **Over / outside the nucleus.** Whether the transcript falls inside the
  nucleus outline. Outside it, the transcript was assigned to the cell only
  because the nucleus was expanded by up to 5 µm, so it is likelier to have
  come from a neighbour.
- **Assigned to cell …, called ….** The cell whose outline contains it, and
  that cell's call: a confident type (singlet or certain doublet), or
  *uncertain*, *rejected* or *not fitted*.

### The verdict: one of five roles

| Hover says | Meaning |
|---|---|
| `qv < 20` | Not counted at all: absent from the matrix RCTD saw. |
| cell not fitted | The cell had too few counts for RCTD; nothing in it was used. |
| not used: not in the reference | The gene is on the Xenium panel but not in the reference, so RCTD has no profile for it (IGHGP, CXCR1, AIRE, IFNB1, IL13). |
| not used: dropped by the DE filter | The gene is in the reference, but RCTD's per-cell fit only uses genes that differ enough between types; in this cell's tile this one was dropped. Filters are per tile, so the same gene can be used in one tile and not another. |
| **used** | The transcript counted towards the call. The remaining lines say how. |

### For a used transcript

- **First type, second type; pair weights.** RCTD's two best types for the
  cell (`first_type`, `second_type`) and the weights from its fit of that pair
  (`rctd_weights_unconfident`). For confident calls the first type has the
  larger weight. For rejected and uncertain cells the two can disagree: the
  type order is RCTD's, not an order by weight.
- **Expected per 100 counts of a pure cell.** How many copies of this gene
  RCTD expects in 100 counts of a cell made entirely of each type. These are
  RCTD's profiles for the cell's tile, after its adjustment for differences
  between the reference platform and Xenium. They need not sum to 100 over
  genes. *Highest* lists the three types that express the gene most.
- **⇒ favours A over B (log2 ratio).** The log2 of the first type's expected
  level over the second type's. Positive favours the first type, negative the
  second; within ±0.5 it is called neutral. A ratio of +8 means one copy of
  this gene is 2⁸ = 256 times likelier from a pure cell of the first type than
  of the second, under a plain Poisson model.

### What the log2 ratio is not

- **Not RCTD's exact contribution.** RCTD's likelihood adds a lognormal noise
  term (sigma, 0.53–0.88 across tiles here), which damps any single
  transcript's pull. The ratio gives direction and relative strength.
- **Not evidence about other types.** It compares only the cell's two best
  types. A transcript can favour the first type over the second while being
  far more typical of a third type that RCTD never considered for this cell;
  *highest* shows when that is so.
- **Not proof of origin.** A transcript that strongly favours another type
  (JCHAIN in a B cell, EPCAM in a fibroblast) may have been made by a
  neighbouring cell. Check its position against the outlines before reading
  it as the cell's own.
- **Profiles of exactly 0** are compared at 0.001 per 100 counts, so the
  ratio stays finite.

### Hovering a cell

The cell's ID, call, RCTD class (`singlet`, `doublet_certain`,
`doublet_uncertain`, `reject`), its first and second types and their pair
weights. A cell that was not fitted shows only that.
