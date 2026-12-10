# Per-feature quality from the transcript table

Summarises each panel feature by abundance, how often its molecules fall
inside a nucleus, how far they sit from the nearest nucleus, and how
often they were assigned to a cell at all. Control features are profiled
alongside the genes to give the background its own measured scale rather
than an assumed one.

## Usage

``` r
panelQC(
  points,
  qv_min = 20,
  unassigned = "UNASSIGNED",
  control_pattern = "^(NegControl|Unassigned|BLANK|antisense)",
  nd_quantile = 0.9
)
```

## Arguments

- points:

  the transcript table: an arrow Dataset, a path to a Parquet file or
  directory, or a data frame. The columns used are `feature_name`, `qv`,
  `cell_id`, `overlaps_nucleus` and `nucleus_distance`.

- qv_min:

  Phred-scale decoding quality floor; 20 is the platform-recommended
  cut.

- unassigned:

  the sentinel value `cell_id` takes for a molecule not assigned to any
  cell.

- control_pattern:

  regular expression identifying control features. Applied in R after
  aggregation, never pushed down: `feature_name` is dictionary-encoded,
  and arrow has no regex kernel for dictionary columns, so a pushed-down
  `grepl` fails outright.

- nd_quantile:

  quantile of gene mean-nucleus-distance above which a gene is flagged
  as poorly localised.

## Value

A `DataFrame`, one row per feature, with `n`, `in_nuc`, `mean_nd`,
`assign_rate`, `is_control`, `class` and `flags`. `metadata()` carries
the per-control-class summary and the thresholds used.

## Details

**Why localisation matters.** Mean distance to the nearest nucleus
separates two things that cell-level analysis cannot. A gene whose
molecules decode correctly but sit far from nuclei is a gene whose
counts are distributed into whatever segmentation mask claims the
territory, so apparent enrichment of that gene in a cell population may
be ambient pick-up rather than expression. Running this before any
marker-based reasoning is cheaper than discovering it afterwards; see
[`ambientGradedEnrichment`](https://github.com/vjcitn/spatialDataJourneys/reference/ambientGradedEnrichment.md)
for the corresponding test.

**Why controls agreeing is good news.** When the negative control
classes – probe, codeword and unassigned-codeword – have similar
per-feature counts, background is decoding noise distributed evenly
across codewords. When the probe class runs much higher, background is
non-specific binding to tissue, which is a different and worse problem.
