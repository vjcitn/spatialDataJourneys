"""Whole-section napari viewer of the xenpanc RCTD calls over the H&E, with
transcripts loaded for the visible area once zoomed in.

    XENPANC_HE=... XENPANC_HE_ALIGNMENT=... \\
      $XENPANC_PY section_view.py STORE TXDIR [--center X Y] [--palette P.json]

(or runsec.sh, which takes these from environment variables)

STORE  the SpatialData store whose table carries the rctd_* columns
       (written by write_calls.R with spatialdataR's
       writeTable()); cell segmentation and cell-level hover come from it.
TXDIR  the output of section_tx.R: every transcript's role and profile
       values, partitioned in bands of y.

Zoomed out, cells are coloured by call over the H&E. When the visible
field is narrower than MAX_FOV µm, the transcripts in view are read
(about 0.01 s) and drawn; moving the mouse onto one, or onto a cell,
explains it in the right-hand panel, with the same text as the Shiny app
and napari_view.py (hover-guide.md explains it).

--palette: a JSON object mapping each rctd_call value to a colour
("#rrggbb"), in legend order. Without it the xenpanc colours (PAL) are
used, and any call they lack gets a generated colour.

XENPANC_HE / XENPANC_HE_ALIGNMENT: the 10x H&E OME-TIFF and its alignment
CSV (as for he_patch.py). If either is unset the viewer runs without H&E.
Needs a Python with spatialdata >= 0.9 / zarr >= 3 (to read the Zarr v3
store), napari, tifffile, pyarrow, scipy: requirements.txt here.
"""
import argparse
import json
import os
import time

import dask.array as da
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import pyarrow.parquet as pq
import napari
import spatialdata as sd
import tifffile
import zarr
from napari.utils.colormaps import DirectLabelColormap
from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import QLabel, QScrollArea, QVBoxLayout, QWidget
from scipy.spatial import cKDTree

PX = 0.2125     # microns per Xenium morphology pixel
MAX_FOV = 200   # load transcripts when the view is narrower than this both ways (µm)
START_FOV = 120 # opening view, along its longer side (µm)
PICK_PX = 6     # a transcript within this many screen pixels is picked
FLOOR_P = 1e-5  # profiles of exactly 0 are compared at this level
PAL = {"B.Cells": "#E69F00", "Endothelium": "#56B4E9", "Epithelium": "#009E73",
       "Fibroblast": "#F0E442", "Myeloid": "#0072B2", "Plasma": "#D55E00",
       "T.Cells": "#CC79A7", "uncertain": "#555555", "rejected": "#999999",
       "not fitted": "#DDDDDD"}
## for calls PAL lacks, when no --palette is given (Tol's muted scheme)
SPARE = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
         "#CC6677", "#882255", "#AA4499", "#661100", "#6699CC", "#AA4466"]
HINT = "Zoom in (view under %d µm across) to load transcripts; move the mouse over a cell." % MAX_FOV


def rgba(h, a=1.0):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)] + [a])


def palette(calls, path=None):
    """call -> colour, in legend order; every call in the table gets one."""
    pal = dict(json.load(open(path))) if path else dict(PAL)
    miss = [c for c in pd.unique(calls) if c not in pal]
    if path and miss:
        raise SystemExit(f"{path} has no colour for {miss}")
    for k, c in enumerate(miss):
        pal[c] = SPARE[k % len(SPARE)]
    if len(miss) > len(SPARE):
        print(f"{len(miss)} calls without a colour share {len(SPARE)} generated ones; "
              "pass --palette for distinct colours")
    used = set(calls)  # the legend shows only calls present
    return {k: c for k, c in pal.items() if k in used}


def per100(p):
    return "%.2f" % (100 * p) if p >= 0.01 else "%.3f" % (100 * p)


# ---------------------------------------------------------------- data

def read_cells(store):
    """The table, keyed by cell_id, with the label id of each cell."""
    t = sd.read_zarr(store, selection=("tables",)).tables["table"]
    at = zarr.open_group(os.path.join(store, "tables", "table"), mode="r").attrs
    ik = t.uns.get("spatialdata_attrs", at)["instance_key"]  # writeTable drops uns
    obs = t.obs
    need = ["rctd_call", "rctd_class", "rctd_first", "rctd_second",
            "rctd_w_first", "rctd_w_second", "rctd_tile"]
    miss = [c for c in need if c not in obs]
    if miss:
        raise SystemExit(f"{store}: table lacks {miss}; write the calls first (write_calls.R)")
    cells = pd.DataFrame({"cell_id": obs["cell_id"].astype(str).to_numpy(),
                          "label": obs[ik].to_numpy().astype(int),
                          "call": obs["rctd_call"].astype(str).to_numpy(),
                          "cls": obs["rctd_class"].astype(object).to_numpy(),
                          "first": obs["rctd_first"].astype(object).to_numpy(),
                          "second": obs["rctd_second"].astype(object).to_numpy(),
                          "w1": obs["rctd_w_first"].to_numpy(float),
                          "w2": obs["rctd_w_second"].to_numpy(float),
                          "tile": obs["rctd_tile"].astype(object).to_numpy()})
    return cells.set_index("cell_id", drop=False)


def pyramid(tree, squeeze_c=False):
    out = []
    for k in sorted(tree.keys(), key=lambda k: int(k.lstrip("scale") or 0)):
        a = next(iter(tree[k].values())).data
        out.append(a[0] if squeeze_c else a)
    return out


def he_layer(viewer):
    he, al = os.environ.get("XENPANC_HE"), os.environ.get("XENPANC_HE_ALIGNMENT")
    if not (he and al):
        print("no H&E: set XENPANC_HE and XENPANC_HE_ALIGNMENT for the underlay")
        return None
    for v, p in (("XENPANC_HE", he), ("XENPANC_HE_ALIGNMENT", al)):
        if not os.path.isfile(p):
            raise SystemExit(f"{v} is {p}, which is not a file")
    M = np.loadtxt(al, delimiter=",")  # H&E (column, row, 1) -> Xenium pixels
    tf = tifffile.TiffFile(he)          # kept open for the session
    g = zarr.open(tf.series[0].aszarr(), mode="r")
    levels = [da.from_zarr(g[str(k)]) for k in range(len(tf.series[0].levels))]
    ## napari works in (row, column) -> (y, x) microns
    A = PX * np.array([[M[1, 1], M[1, 0], M[1, 2]],
                       [M[0, 1], M[0, 0], M[0, 2]],
                       [0, 0, 1 / PX]])
    return viewer.add_image(levels, multiscale=True, rgb=True, affine=A, name="H&E", units="um")


# ---------------------------------------------------------------- hover text

class Explainer:
    def __init__(self, cells, txdir):
        self.cells = cells
        meta = json.load(open(os.path.join(txdir, "meta.json")))
        self.roles = meta["roles"]
        self.n_genes = meta["n_genes"]
        self.n_kept = meta["n_kept"]
        t3 = pq.read_table(os.path.join(txdir, "top3.parquet")).to_pandas()
        self.top3 = dict(zip(zip(t3.tile, t3.gene), t3.top))

    def cell(self, cid):
        c = self.cells.loc[cid]
        if c.call == "not fitted":
            return f"<b>cell {cid}</b><br>not fitted: too few counts for RCTD"
        return (f"<b>cell {cid}</b>: {c.call}<br>RCTD class {c.cls}"
                f"<br>first type {c['first']}, second type {c.second}"
                f"<br>pair weights {c['first']} {c.w1:.2f} + {c.second} {c.w2:.2f}")

    def tx(self, r):
        g, role = r.gene, self.roles[int(r.role)]
        head = "<b>%s</b> transcript, qv %.0f, %s nucleus" % (
            g, r.qv, "over the" if r.nuc else "outside the")
        if role == "below qv 20":
            return head + "<br>qv < 20: below Xenium's quality cutoff; not in the count matrix"
        if role == "no cell":
            return head + "<br>assigned to no cell: counts towards no cell"
        c = self.cells.loc[r.cell_id]
        where = f"<br>assigned to cell {r.cell_id}, called <b>{c.call}</b>"
        if role == "cell not fitted":
            return head + where + "<br>the cell was not fitted (too few counts): no role in any call"
        if role == "gene not in reference":
            return head + where + "<br><b>not used</b>: gene is on the panel but not in the reference"
        if role == "dropped by DE filter":
            return head + where + (
                "<br><b>not used</b> in the per-cell fit: RCTD's differential-expression"
                f"<br>filter dropped {g} in tile {c.tile} "
                f"({self.n_kept[c.tile]} of {self.n_genes} shared genes were kept)")
        a, b, pa, pb = c["first"], c.second, float(r.pa), float(r.pb)
        lr = np.log2(max(pa, FLOOR_P) / max(pb, FLOOR_P))
        verdict = (f"about neutral between {a} and {b}" if abs(lr) < 0.5 else
                   f"favours <b>{a}</b> over {b}" if lr > 0 else f"favours <b>{b}</b> over {a}")
        return (head + where + f"<br><b>used</b> in the per-cell fit (tile {c.tile})"
                f"<br>RCTD's first type {a}, second type {b}; pair weights {c.w1:.2f}, {c.w2:.2f}"
                f"<br>{g} expected per 100 counts of a pure cell:"
                f"<br>  {a} {per100(pa)} vs {b} {per100(pb)}"
                f"<br>  highest: {self.top3[(c.tile, g)]}"
                f"<br>⇒ {verdict} (log2 ratio {lr:+.1f})")


# ---------------------------------------------------------------- viewer

def main(store, txdir, center, screenshot=None, tour=None, palette_file=None):
    t0 = time.time()
    cells = read_cells(store)
    ex = Explainer(cells, txdir)
    band = json.load(open(os.path.join(txdir, "meta.json")))["band"]
    txds = ds.dataset(os.path.join(txdir, "tx"), partitioning="hive")
    s = sd.read_zarr(store, selection=("images", "labels"))

    pal = palette(cells.call.to_numpy(), palette_file)
    name = os.path.basename(os.path.normpath(store))
    v = napari.Viewer(title=f"{name}: RCTD calls (from the table written by writeTable)")
    cam = v.scene.camera if hasattr(v, "scene") else v.camera  # moved in napari 0.10
    he = he_layer(v)
    v.add_image(pyramid(s.images["morphology_focus"], squeeze_c=True), multiscale=True,
                name="DAPI (morphology_focus)", colormap="gray", scale=(PX, PX),
                visible=he is None, units="um")
    colors = {None: np.zeros(4), 0: np.zeros(4)}
    for lab_id, call in zip(cells.label.to_numpy(), cells.call.to_numpy()):
        colors[int(lab_id)] = rgba(pal[call])
    lab = v.add_labels(pyramid(s.labels["cell_labels"]), multiscale=True, scale=(PX, PX),
                       name="cells (RCTD call)", opacity=0.4, units="um")
    lab.colormap = DirectLabelColormap(color_dict=colors)
    cid_of_label = dict(zip(cells.label.to_numpy(), cells.cell_id.to_numpy()))
    pts = v.add_points(np.empty((0, 2)), name="transcripts", size=0.5, face_color="black",
                       border_width=0, units="um")
    here = v.add_points(np.empty((0, 2)), name="under the mouse", size=2.0,
                        face_color="transparent", border_color="red", border_width=0.15, units="um")

    ## the explanation panel
    label = QLabel(HINT)
    label.setTextFormat(Qt.RichText)
    label.setWordWrap(True)
    label.setAlignment(Qt.AlignTop | Qt.AlignLeft)
    label.setStyleSheet("font-size: 13px; padding: 6px;")
    sw = " ".join(f'<span style="background-color:{c}">&nbsp;&nbsp;&nbsp;&nbsp;</span>&nbsp;{k}&nbsp;&nbsp;'
                  for k, c in pal.items())
    key = QLabel(f"<small>Cell fill: {sw}</small>")
    key.setTextFormat(Qt.RichText)
    key.setWordWrap(True)
    status = QLabel("")
    status.setStyleSheet("color: grey; padding: 6px;")
    box = QWidget()
    lay = QVBoxLayout(box)
    for w in (key, status, label):
        lay.addWidget(w)
    lay.addStretch()
    scroll = QScrollArea()
    scroll.setWidgetResizable(True)
    scroll.setWidget(box)
    scroll.setMinimumWidth(420)
    v.window.add_dock_widget(scroll, name="How each transcript enters the call", area="right")

    st = {"tx": None, "tree": None, "box": None, "last": None}

    def visible_box():
        h, w = v.canvas.size
        cy, cx = cam.center[-2:]
        hw, hh = w / cam.zoom / 2, h / cam.zoom / 2
        return cx - hw, cx + hw, cy - hh, cy + hh

    def refresh():
        try:
            load()
        except RuntimeError:  # a refresh queued as the window closed
            pass

    def load():
        x0, x1, y0, y1 = visible_box()
        side = max(x1 - x0, y1 - y0)
        if side > MAX_FOV:
            if st["tx"] is not None:
                pts.data = np.empty((0, 2))
                st.update(tx=None, tree=None, box=None)
            status.setText(f"view is {side:.0f} µm across: zoom in below {MAX_FOV} µm for transcripts")
            return
        if st["box"] and st["box"][0] <= x0 and st["box"][1] >= x1 and st["box"][2] <= y0 and st["box"][3] >= y1:
            return  # already loaded
        mx, my = 0.5 * (x1 - x0), 0.5 * (y1 - y0)  # a margin: small pans need no query
        bx = (x0 - mx, x1 + mx, y0 - my, y1 + my)
        t = time.time()
        f = ((ds.field("band") >= int(bx[2] // band)) & (ds.field("band") <= int(bx[3] // band)) &
             (ds.field("x") >= bx[0]) & (ds.field("x") < bx[1]) &
             (ds.field("y") >= bx[2]) & (ds.field("y") < bx[3]))
        tx = txds.to_table(filter=f).to_pandas().reset_index(drop=True)
        xy = tx[["y", "x"]].to_numpy(float)
        pts.data = xy
        st.update(tx=tx, tree=cKDTree(xy) if len(xy) else None, box=bx, last=None)
        status.setText(f"{len(tx):,} transcripts loaded in {time.time() - t:.2f} s")

    timer = QTimer()
    timer.setSingleShot(True)
    timer.timeout.connect(refresh)
    cam.events.center.connect(lambda e: timer.start(250))
    cam.events.zoom.connect(lambda e: timer.start(250))

    def explain(viewer, event):
        pos = np.asarray(viewer.cursor.position)[-2:]
        if st["tree"] is not None:
            d, i = st["tree"].query(pos)
            if d <= PICK_PX / cam.zoom:
                if st["last"] != ("tx", i):
                    st["last"] = ("tx", i)
                    label.setText(ex.tx(st["tx"].iloc[i]))
                    here.data = pts.data[i:i + 1]
                return
        here.data = np.empty((0, 2))
        val = lab.get_value(viewer.cursor.position, world=True)
        if isinstance(val, tuple):  # multiscale: (level, value)
            val = val[1]
        cid = cid_of_label.get(int(val)) if val else None
        if cid is not None:
            if st["last"] != ("cell", cid):
                st["last"] = ("cell", cid)
                more = "Move onto a dot for its transcript." if st["tx"] is not None else HINT
                label.setText(ex.cell(cid) + f"<br><br><i>{more}</i>")
        elif st["last"] is not None:
            st["last"] = None
            label.setText(HINT)
    v.mouse_move_callbacks.append(explain)

    v.scale_bar.visible = True
    v.layers.selection.active = lab
    cam.center = (center[1], center[0])

    def start():  # once the canvas has its size: START_FOV µm along its longer side
        cam.zoom = max(v.canvas.size) / START_FOV
        refresh()
    QTimer.singleShot(300, start)
    print(f"viewer ready in {time.time() - t0:.0f} s", flush=True)

    if screenshot:
        v.window._qt_window.resize(1800, 1000)

        def probe():
            if st["tx"] is not None and len(st["tx"]):
                used = np.where(st["tx"].role.to_numpy() == 0)[0]
                j = used[np.argmin(np.hypot(st["tx"].x.to_numpy()[used] - center[0],
                                            st["tx"].y.to_numpy()[used] - center[1]))]
                v.cursor.position = (float(st["tx"].y[j]), float(st["tx"].x[j]))
                explain(v, None)
            print("status:", status.text(), flush=True)
            print("panel:", label.text(), flush=True)
            QTimer.singleShot(1000, lambda: v.screenshot(screenshot, canvas_only=False))
            QTimer.singleShot(1500, lambda: setattr(cam, "zoom", 0.06))
            QTimer.singleShot(7000, lambda: (
                print("zoomed out status:", status.text(), flush=True),
                v.screenshot(screenshot.replace(".png", "_whole.png"), canvas_only=True),
                v.close()))
        QTimer.singleShot(10000, probe)
        QTimer.singleShot(120000, v.close)  # never hang
    if tour:  # screencast: scripted moves, one PNG per frame (screencast/)
        import sys
        from types import SimpleNamespace
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "screencast"))
        from screencast_tour import run_tour
        run_tour(SimpleNamespace(v=v, cam=cam, st=st, refresh=refresh, ex=ex, lab=lab,
                                 here=here, label=label, status=status, store=store,
                                 center=center, hint=HINT), tour)
    napari.run()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("store", help="SpatialData store with rctd_* table columns")
    ap.add_argument("txdir", help="directory written by section_tx.R")
    ap.add_argument("--center", nargs=2, type=float, default=(6930, 1890), metavar=("X", "Y"),
                    help="start here, in microns (default 6930 1890)")
    ap.add_argument("--palette", help="JSON file: rctd_call value -> colour, in legend order")
    ap.add_argument("--screenshot", help=argparse.SUPPRESS)  # test: save views and exit
    ap.add_argument("--tour", help=argparse.SUPPRESS)  # screencast frames into this directory
    a = ap.parse_args()
    for p in (os.path.join(a.txdir, "meta.json"), a.store):
        if not os.path.exists(p):
            ap.error(f"{p} not found")
    main(a.store, a.txdir, a.center, a.screenshot, a.tour, a.palette)
