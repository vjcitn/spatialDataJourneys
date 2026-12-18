# Viewing the xenpanc calls with their transcripts

Scripts for seeing how each transcript entered RCTD's call for its cell,
on the xenpanc section (`xenpancStore()`, `xenpancResult()`). The hover
text is the same in all three viewers; `hover-guide.md` explains it.
Confident calls get a type colour; uncertain, rejected and not-fitted
cells get three greys.

No script here names a local path. Inputs come from arguments or from
these environment variables:

| Variable | What | Needed by |
|---|---|---|
| `XENPANC_PY` | a Python with `requirements.txt` installed | `runsec.sh` |
| `XENPANC_CALLS_STORE` | the store written by `write_calls.R` | `runsec.sh` |
| `XENPANC_SECTION_TX` | the directory written by `section_tx.R` | `runsec.sh` |
| `XENPANC_HE`, `XENPANC_HE_ALIGNMENT` | 10x H&E OME-TIFF and its alignment CSV (as for `../he_patch.py`) | optional H&E underlay |
| `SDR_LIB` | a library with devel spatialdataR (`writeTable()`) and Rarr >= 2.3.11 | `write_calls.R`, unless installed |
| `SDJ_SRC` | a spatialDataJourneys checkout, loaded with pkgload | optional, all R scripts |

`D` below is this directory:
`D=$(Rscript -e 'cat(system.file("scripts/viz", package = "spatialDataJourneys"))')`.

## Whole section in napari (`runsec.sh`)

Cells coloured by call over the full-resolution H&E. Once the view is
under 200 µm across, the transcripts in view load (about 0.05 s) and the
right-hand panel explains the transcript or cell under the mouse.

1. **Python.** `python3.12 -m venv venv && venv/bin/pip install -r $D/requirements.txt`.
   The store is Zarr v3; spatialdata < 0.9 / zarr 2 cannot read it.
2. **Write the calls into a copy of the store** (never the cached one):
   ```sh
   cp -cR "$(Rscript -e 'cat(spatialDataJourneys::xenpancStore())')" XZARR_calls
   Rscript $D/write_calls.R XZARR_calls
   ```
   Adds 14 `rctd_*` columns to the table and checks the round trip.
   The cell-level hover reads them.
3. **Precompute transcript roles** (17 s, 484 MB; deterministic):
   `Rscript $D/section_tx.R section_tx`.
   The roles and profile values come from the RCTD result, not the store.
4. **Run:**
   ```sh
   export XENPANC_PY=$PWD/venv/bin/python XENPANC_CALLS_STORE=$PWD/XZARR_calls \
          XENPANC_SECTION_TX=$PWD/section_tx
   export XENPANC_HE=... XENPANC_HE_ALIGNMENT=...   # optional
   $D/runsec.sh --center 6930 1890
   ```

`view_calls.py` is a simpler whole-section view of the written calls,
without transcripts: `$XENPANC_PY $D/view_calls.py XZARR_calls`.

## One region in napari (`export_napari.R`, `napari_view.py`)

```sh
Rscript $D/export_napari.R 6930 1890 150 region   # centre and half-width, µm
python3 $D/napari_view.py region [--3d]
```

`--3d` draws transcripts at their z. Needs napari, pyarrow, pandas,
scipy; for the H&E, tifffile.

## In a browser (`txhover.R`, `app.R`)

`Rscript $D/txhover.R 6930 1890 30 .` writes one plotly window.
`Rscript -e 'shiny::runApp("'$D'")'` lets you pick windows on an
overview; each opens in a new tab. `txwindow.R` holds the code both share.

## Screencast

`screencast/make-screencast.md` rebuilds the 77 s video of the R data
structures and a tour of this viewer, from real output.
