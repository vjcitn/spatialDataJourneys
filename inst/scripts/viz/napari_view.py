"""View an exported xenpanc region in napari, with a panel explaining the
transcript (or cell) under the mouse.

    python3 napari_view.py outdir [--3d]

outdir is written by export_napari.R. Coordinates are microns, y down, as
in the morphology image. The panel shows the same text as the Shiny app's
hovers; hover-guide.md explains it.

Optional H&E underlay: set XENPANC_HE, XENPANC_HE_ALIGNMENT (as for
he_patch.py, which is read from the parent directory of this script). The H&E is resampled onto the region at
0.25 µm per pixel. Without them the viewer runs without H&E.

--3d draws transcripts at their z (µm); the outlines stay in the plane
z = 0, below them. Toggle 2D/3D with the viewer's 2D/3D button.

Needs napari, pyarrow, pandas, numpy, scipy (and tifffile, zarr < 3 for
the H&E).
"""
import importlib.util
import json
import os
import sys

import numpy as np
import pyarrow.parquet as pq
import napari
from qtpy.QtCore import Qt
from qtpy.QtWidgets import QLabel, QScrollArea, QVBoxLayout, QWidget
from scipy.spatial import cKDTree

HE_RES = 0.25  # microns per H&E pixel in the underlay
PICK_PX = 6    # a transcript within this many screen pixels is picked


def read(outdir, name):
    return pq.read_table(os.path.join(outdir, name)).to_pandas()


def polygons(xy):
    """napari polygons ([y, x] vertex arrays) and the shape each belongs to."""
    xy = xy.sort_index(kind="stable")
    rings = [g for _, g in xy.groupby("ring", sort=True)]
    return ([g[["y", "x"]].to_numpy() for g in rings],
            np.array([g["shape"].iloc[0] for g in rings]) - 1)


def hex_rgba(h, alpha):
    h = h.lstrip("#")
    return [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)] + [alpha]


def he_underlay(meta):
    he, al = (os.environ.get(v) for v in ("XENPANC_HE", "XENPANC_HE_ALIGNMENT"))
    if not (he and al):
        print("no H&E: set XENPANC_HE and XENPANC_HE_ALIGNMENT for the underlay")
        return None
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "he_patch.py")
    spec = importlib.util.spec_from_file_location("he_patch", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    x0, y0 = meta["cx"] - meta["h"], meta["cy"] - meta["h"]
    x1, y1 = meta["cx"] + meta["h"], meta["cy"] + meta["h"]
    img = mod.he_patch(he, al, x0, x1, y0, y1, HE_RES)
    return img, (y0 + HE_RES / 2, x0 + HE_RES / 2)


def legend_html(meta):
    sw = "".join(
        f'<span style="background-color:{meta["palette"][k]}">&nbsp;&nbsp;&nbsp;&nbsp;</span>'
        f"&nbsp;{k}&nbsp;&nbsp; " for k in meta["levels"])
    return f"<small>Cell fill: {sw}</small>"


def main(outdir, three_d=False):
    meta = json.load(open(os.path.join(outdir, "meta.json")))
    tx = read(outdir, "tx.parquet")
    cells = read(outdir, "cells.parquet")
    cpoly, cshape = polygons(read(outdir, "cells_xy.parquet"))
    npoly, _ = polygons(read(outdir, "nuclei_xy.parquet"))

    viewer = napari.Viewer(title=f"xenpanc transcripts at ({meta['cx']:g}, {meta['cy']:g}) µm")

    he = he_underlay(meta)
    if he is not None:
        viewer.add_image(he[0], rgb=True, scale=(HE_RES, HE_RES), translate=he[1], name="H&E")

    call = cells["call"].to_numpy()[cshape]
    viewer.add_shapes(
        cpoly, shape_type="polygon", name="cells",
        face_color=[hex_rgba(meta["palette"][c], 0.35) for c in call],
        edge_color="#595959", edge_width=0.25,
        features={"cell_id": cells["cell_id"].to_numpy()[cshape], "call": call})
    viewer.add_shapes(npoly, shape_type="polygon", name="nuclei",
                      face_color="transparent", edge_color="#404040", edge_width=0.2)

    xy = tx[["y", "x"]].to_numpy()
    pts = np.column_stack([tx["z"].to_numpy(), xy]) if three_d else xy
    viewer.add_points(pts, name="transcripts", size=0.5, face_color="black",
                      border_width=0, out_of_slice_display=True,
                      features=tx[["gene", "role", "qv", "cell_id"]])
    here = viewer.add_points(np.empty((0, pts.shape[1])), name="under the mouse", size=2.0,
                             face_color="transparent", border_color="red", border_width=0.15)

    ## the explanation panel
    label = QLabel("Move the mouse over a transcript or a cell.")
    label.setTextFormat(Qt.RichText)
    label.setWordWrap(True)
    label.setAlignment(Qt.AlignTop | Qt.AlignLeft)
    label.setStyleSheet("font-size: 13px; padding: 6px;")
    key = QLabel(legend_html(meta))
    key.setTextFormat(Qt.RichText)
    key.setWordWrap(True)
    box = QWidget()
    lay = QVBoxLayout(box)
    lay.addWidget(key)
    lay.addWidget(label)
    lay.addStretch()
    scroll = QScrollArea()
    scroll.setWidgetResizable(True)
    scroll.setWidget(box)
    viewer.window.add_dock_widget(scroll, name="How each transcript enters the call", area="right")

    tree = cKDTree(xy)
    hover = tx["hover"].to_numpy()
    chover = dict(zip(cells["cell_id"], cells["hover"]))
    cell_layer = viewer.layers["cells"]
    state = {"last": None}

    @viewer.mouse_move_callbacks.append
    def explain(viewer, event):
        pos = np.asarray(viewer.cursor.position)[-2:]
        d, i = tree.query(pos)
        if d <= PICK_PX / viewer.camera.zoom:
            if state["last"] != ("tx", i):
                state["last"] = ("tx", i)
                label.setText(hover[i])
                here.data = pts[i:i + 1]
            return
        here.data = np.empty((0, pts.shape[1]))
        v = cell_layer.get_value(viewer.cursor.position, world=True)
        s = v[0] if isinstance(v, tuple) else None
        if s is not None:
            cid = cell_layer.features["cell_id"].iloc[s]
            if state["last"] != ("cell", cid):
                state["last"] = ("cell", cid)
                label.setText(chover[cid] + "<br><br><i>Move onto a dot for its transcript.</i>")
        elif state["last"] is not None:
            state["last"] = None
            label.setText("Move the mouse over a transcript or a cell.")

    viewer.scale_bar.visible = True
    viewer.scale_bar.unit = "um"
    viewer.reset_view()
    print(f"{len(tx)} transcripts, {len(cells)} cells, {len(npoly)} nuclei")
    napari.run()


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 epilog="See the module docstring for the H&E variables.")
    ap.add_argument("outdir", help="directory written by export_napari.R")
    ap.add_argument("--3d", dest="three_d", action="store_true",
                    help="draw transcripts at their z")
    args = ap.parse_args()
    if not os.path.isfile(os.path.join(args.outdir, "meta.json")):
        ap.error(f"{args.outdir} has no meta.json; run export_napari.R first")
    main(args.outdir, three_d=args.three_d)
