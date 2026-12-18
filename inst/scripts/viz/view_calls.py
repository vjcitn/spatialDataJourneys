"""Open the store rewritten by write_calls.R in napari, with the cell
segmentation coloured by the RCTD call written into the table.

    $XENPANC_PY view_calls.py XZARR_calls [--screenshot out.png]

Needs a Python with spatialdata >= 0.9, zarr >= 3 and napari 0.10
(requirements.txt here); spatialdata 0.3 / zarr 2 cannot read Zarr v3.

Notes:
- writeTable() (spatialdataR devel; HelenaLC/spatialdataR#312) drops
  uns/spatialdata_attrs, which links the table to cell_labels. The same
  values survive as attributes of the table group, and are copied back
  in memory; the store is not modified.
- napari_spatialdata.Interactive.add_element("cell_labels") never
  returned here (napari 0.10, napari-spatialdata 0.7.4), so the
  multiscale image and labels are added to plain napari directly.
- Hovering a cell shows its id and call in the status bar.
"""
import argparse
import os

import numpy as np
import napari
import spatialdata as sd
import zarr
from napari.utils.colormaps import DirectLabelColormap
from qtpy.QtCore import QTimer

PAL = {"B.Cells": "#E69F00", "Endothelium": "#56B4E9", "Epithelium": "#009E73",
       "Fibroblast": "#F0E442", "Myeloid": "#0072B2", "Plasma": "#D55E00",
       "T.Cells": "#CC79A7", "uncertain": "#555555", "rejected": "#999999",
       "not fitted": "#DDDDDD"}
PX = 0.2125  # microns per pixel; "global" is pixels, layers are scaled to microns


def rgba(h, a=1.0):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)] + [a])


def pyramid(tree, squeeze_c=False):
    out = []
    for k in sorted(tree.keys(), key=lambda k: int(k.lstrip("scale") or 0)):
        a = next(iter(tree[k].values())).data
        out.append(a[0] if squeeze_c else a)
    return out


def main(store, screenshot=None):
    s = sd.read_zarr(store, selection=("images", "labels", "tables"))
    t = s.tables["table"]
    if "spatialdata_attrs" not in t.uns:
        at = zarr.open_group(os.path.join(store, "tables", "table"), mode="r").attrs
        t.uns["spatialdata_attrs"] = {k: at[k] for k in ("region", "region_key", "instance_key")}
        print("restored uns['spatialdata_attrs'] from the table group's attributes (in memory)")
    ik = t.uns["spatialdata_attrs"]["instance_key"]
    print(t.obs["rctd_call"].value_counts().to_string(), flush=True)

    ids = t.obs[ik].to_numpy().astype(int)
    calls = t.obs["rctd_call"].astype(str).to_numpy()
    call_of = dict(zip(ids, calls))
    colors = {None: np.zeros(4), 0: np.zeros(4)}
    for i, c in zip(ids, calls):
        colors[int(i)] = rgba(PAL[c])

    v = napari.Viewer(title="xenpanc: cell_labels coloured by rctd_call "
                            "(table written by spatialdataR::writeTable)")
    v.add_image(pyramid(s.images["morphology_focus"], squeeze_c=True),
                multiscale=True, name="morphology_focus", colormap="gray",
                scale=(PX, PX), units="um")
    lab = v.add_labels(pyramid(s.labels["cell_labels"]), multiscale=True,
                       name="cell_labels (rctd_call)", opacity=0.6,
                       scale=(PX, PX), units="um")
    lab.colormap = DirectLabelColormap(color_dict=colors)
    v.scale_bar.visible = True

    def status(viewer, event):
        val = lab.get_value(viewer.cursor.position, world=True)
        if isinstance(val, tuple):  # multiscale: (level, value)
            val = val[1]
        if val:
            y, x = viewer.cursor.position
            viewer.status = (f"cell {val}: {call_of.get(int(val), 'not in table')}"
                             f"   ({x:.0f}, {y:.0f}) µm")
    v.mouse_move_callbacks.append(status)

    v.camera.center = (1890, 6930)  # the 7-type window, microns
    v.camera.zoom = 1 / PX
    print("viewer ready", flush=True)
    if screenshot:
        def whole():
            v.screenshot(screenshot, canvas_only=True)
            v.cursor.position = (1890, 6930)
            status(v, None)
            print("status at centre:", v.status, flush=True)
            v.reset_view()
            QTimer.singleShot(8000, lambda: (
                v.screenshot(screenshot.replace(".png", "_whole.png"), canvas_only=True),
                v.close()))
        QTimer.singleShot(8000, whole)
        QTimer.singleShot(120000, v.close)  # never hang
    napari.run()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("store")
    ap.add_argument("--screenshot", help="save two views to this PNG and exit")
    a = ap.parse_args()
    main(a.store, a.screenshot)
