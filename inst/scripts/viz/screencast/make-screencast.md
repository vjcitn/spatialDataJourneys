# Making the screencast

A 77 s, 1080p video: the key R data structures, then the whole-section
napari viewer (`../section_view.py`) at several scales. It is built from
real output rather than recorded from the screen: the R console output is
what the commands printed, typed out; every napari frame is a screenshot
of the viewer, driven by `screencast_tour.py`. The R captions are in
`compose.py`, the napari ones in `screencast_tour.py`.

The video built on 2026-12-18 is the asset of the GitHub release
`screencast-2026-12-18` (not a package release):
https://github.com/vjcitn/spatialDataJourneys/releases/download/screencast-2026-12-18/xenpanc_calls_tour.mp4

Prerequisites: the steps of `../make-section-view.md` (venv, `XZARR_calls`,
`section_tx`), and the environment variables there.

```sh
S=$(Rscript -e 'cat(system.file("scripts/viz/screencast", package = "spatialDataJourneys"))')
mkdir work && cd work
ln -s "$XENPANC_CALLS_STORE" XZARR_calls; ln -s "$XENPANC_SECTION_TX" section_tx

## 1. the R session (SDR_LIB: devel spatialdataR, to read the written store)
Rscript $S/capture.R $S/cmds.txt session.json

## 2. the napari frames (about 1.5 min; the window opens on screen)
$XENPANC_PY $S/../section_view.py XZARR_calls section_tx --tour frames

## 3. compose and encode, in any Python with pillow and imageio-ffmpeg
python3 -m venv encvenv && encvenv/bin/pip install pillow imageio-ffmpeg
encvenv/bin/python $S/compose.py . xenpanc_calls_tour.mp4
```

The tour's stops (centre, scales, the uncertain cell and the three
transcripts nearest the centre) are fixed in `screencast_tour.py`; the
`--center` option of `section_view.py` moves them all.
