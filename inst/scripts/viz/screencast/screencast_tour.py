"""Scripted tour of section_view.py for the screencast: camera moves and
hovers, one PNG per frame, and captions.json. Called by
section_view.py --tour OUTDIR (see make-screencast.md); not for
interactive use. Hovers are set directly (the same text the mouse
gives); rings mark the transcript or cell "under the mouse".
"""
import json
import os

import numpy as np
import pandas as pd
import spatialdata as sd
from qtpy.QtCore import QTimer


def run_tour(ns, outdir):
    v, cam, st, refresh, ex = ns.v, ns.cam, ns.st, ns.refresh, ns.ex
    lab, here, label, status = ns.lab, ns.here, ns.label, ns.status
    store, center, HINT = ns.store, ns.center, ns.hint
    label.setStyleSheet("font-size: 16px; padding: 6px;")  # legible in a 1080p video
    from qtpy.QtWidgets import QApplication
    os.makedirs(outdir, exist_ok=True)
    FPS = 12
    v.window._qt_window.resize(1460, 821)
    try:
        v.window._qt_viewer.dockLayerControls.setVisible(False)
        v.window._qt_viewer.dockLayerList.setVisible(False)
    except Exception as e:
        print("could not hide layer controls:", e)
    mark = v.add_points(np.empty((0, 2)), name="cell under the mouse", size=30.0,
                        face_color="transparent", border_color="yellow", border_width=0.12,
                        units="um")
    v.layers.selection.active = lab
    t = sd.read_zarr(store, selection=("tables",)).tables["table"]
    xy = np.asarray(t.obsm["spatial"], float)
    cxy = pd.DataFrame(xy[:, :2], index=t.obs["cell_id"].astype(str), columns=["x", "y"])
    print("centroid range", cxy.x.min(), cxy.x.max(), cxy.y.min(), cxy.y.max(), flush=True)
    W, H = 11700.0, 6000.0
    whole_c = (float(cxy.y.min() + cxy.y.max()) / 2, float(cxy.x.min() + cxy.x.max()) / 2)

    def zoom_for(width_um):
        h, w = v.canvas.size
        return w / width_um

    def zoom_whole():
        h, w = v.canvas.size
        return min(w / W, h / H)

    caps, n = [], [0]

    def shot(cap):
        refresh()
        QApplication.processEvents()
        img = v.screenshot(canvas_only=False, flash=False)
        from PIL import Image
        Image.fromarray(img).save(os.path.join(outdir, "f%04d.png" % n[0]))
        caps.append(cap)
        n[0] += 1

    def fly(c0, z0, c1, z1, secs, cap, ease=True):
        k = int(secs * FPS)
        for i in range(k):
            s = (i + 1) / k
            if ease:
                s = s * s * (3 - 2 * s)
            z = np.exp(np.log(z0) + s * (np.log(z1) - np.log(z0)))
            # move the centre in proportion to the change of scale, so it reads as a zoom
            w = s if z0 == z1 else (1 / z0 - 1 / z) / (1 / z0 - 1 / z1)
            cam.center = (c0[0] + w * (c1[0] - c0[0]), c0[1] + w * (c1[1] - c0[1]))
            cam.zoom = z
            shot(cap)

    def hold(secs, cap):
        for _ in range(int(secs * FPS)):
            shot(cap)

    def hover_tx(role, near):
        tx = st["tx"]
        j = np.where(tx.role.to_numpy() == role)[0]
        j = j[np.argmin(np.hypot(tx.x.to_numpy()[j] - near[0], tx.y.to_numpy()[j] - near[1]))]
        r = tx.iloc[j]
        mark.data = np.empty((0, 2))
        here.size = 3.0
        here.border_width = 0.2
        here.data = np.array([[r.y, r.x]])
        label.setText(ex.tx(r))
        print("tx hover:", label.text()[:120], flush=True)
        return r

    def run():
        cy, cx = center[1], center[0]
        here.data = np.empty((0, 2))
        zw = zoom_whole()
        cam.center = whole_c
        cam.zoom = zw
        hold(3.5, "A Xenium PDAC section: 235,099 cells coloured by RCTD call, over the registered H&E")
        lab.visible = False
        hold(1.5, "The H&E underneath: the 10x pyramid, placed with the 10x alignment file")
        lab.visible = True
        hold(1.0, "The H&E underneath: the 10x pyramid, placed with the 10x alignment file")
        z700 = zoom_for(700)
        fly(whole_c, zw, (cy, cx), z700, 5.0, "Zoom in: the calls follow the tissue's structure")
        hold(1.0, "Grey cells: uncertain (dark), rejected (mid), not fitted (light)")
        unc = ex.cells.index[ex.cells.call.to_numpy() == "uncertain"]
        d = np.hypot(cxy.loc[unc].x - cx, cxy.loc[unc].y - cy)
        cid = d.idxmin()
        mark.data = np.array([[cxy.loc[cid].y, cxy.loc[cid].x]])
        label.setText(ex.cell(cid))
        print("cell hover:", label.text(), flush=True)
        hold(3.5, "Mouse on an uncertain cell: class, two candidate types and pair weights, read from the table written by writeTable()")
        mark.data = np.empty((0, 2))
        label.setText(HINT)
        z120 = zoom_for(80)
        fly((cy, cx), z700, (cy, cx), z120, 3.0, "Under 200 µm across, the transcripts in view load from the precomputed parquet")
        hold(1.5, "Under 200 µm across, the transcripts in view load from the precomputed parquet")
        hover_tx(0, (cx, cy))
        hold(4.0, "A transcript used in the fit: its gene's expected expression in the two candidate types, and which it favours")
        hover_tx(1, (cx, cy))
        hold(3.0, "A transcript RCTD's differential-expression filter dropped for this tile: no part in the call")
        hover_tx(4, (cx, cy))
        hold(2.5, "A transcript outside every cell: counts towards no call")
        here.data = np.empty((0, 2))
        label.setText(HINT)
        fly((cy, cx), z120, (cy, cx + 100), z120, 3.0, "Pan: the next transcripts load in about 0.05 s")
        hold(1.0, "Pan: the next transcripts load in about 0.05 s")
        fly((cy, cx + 100), z120, whole_c, zw, 4.0, "Zoom out: transcripts unload; the calls remain")
        hold(1.0, "Zoom out: transcripts unload; the calls remain")
        json.dump({"fps": FPS, "captions": caps}, open(os.path.join(outdir, "captions.json"), "w"))
        print("frames:", n[0], flush=True)
        v.close()

    QTimer.singleShot(4000, run)
    QTimer.singleShot(900000, v.close)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("store", help="SpatialData store with rctd_* table columns")
    ap.add_argument("txdir", help="directory written by section_tx.R")
    ap.add_argument("--center", nargs=2, type=float, default=(6930, 1890), metavar=("X", "Y"),
                    help="start here, in microns (default 6930 1890)")
    ap.add_argument("--screenshot", help=argparse.SUPPRESS)  # test: save views and exit
    a = ap.parse_args()
    for p in (os.path.join(a.txdir, "meta.json"), a.store):
        if not os.path.exists(p):
            ap.error(f"{p} not found")
    main(a.store, a.txdir, a.center, a.screenshot)
