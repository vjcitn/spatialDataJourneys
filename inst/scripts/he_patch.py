"""Resample the 10x H&E image onto the Xenium micron frame.

    python3 he_patch.py x0 x1 y0 y1 res out.jpg

with the environment variables

    XENPANC_HE            path of the H&E OME-TIFF
    XENPANC_HE_ALIGNMENT  path of its alignment CSV

writes the H&E over x0..x1, y0..y1 microns (y increasing downwards, as in
the morphology image) at res microns per pixel. The alignment CSV is the
3x3 affine 10x publishes beside the H&E, mapping H&E pixels (column, row)
to Xenium morphology pixels; Xenium pixels are 0.2125 microns. Sampling is
nearest-neighbour from the full-resolution level. Points outside the H&E
are white.

Needs numpy, tifffile, zarr (< 3) and Pillow. See make-he-tiles.md.
"""
import os
import sys
import numpy as np
import tifffile
import zarr
from PIL import Image

XENIUM_PX = 0.2125  # microns per morphology pixel


def he_patch(he, alignment, x0, x1, y0, y1, res):
    Minv = np.linalg.inv(np.loadtxt(alignment, delimiter=","))
    u = np.arange(x0, x1, res) + res / 2
    v = np.arange(y0, y1, res) + res / 2
    U, V = np.meshgrid(u, v)
    P = np.stack([U.ravel() / XENIUM_PX, V.ravel() / XENIUM_PX, np.ones(U.size)])
    c, r, _ = Minv @ P  # H&E pixel column and row
    with tifffile.TiffFile(he) as t:
        nr, nc = t.series[0].levels[0].shape[:2]
        arr = zarr.open(t.series[0].aszarr(), mode="r")["0"]
        c0, c1 = int(max(c.min() - 2, 0)), int(min(c.max() + 3, nc))
        r0, r1 = int(max(r.min() - 2, 0)), int(min(r.max() + 3, nr))
        sub = np.asarray(arr[r0:r1, c0:c1, :])
    ci = np.clip(np.round(c - c0).astype(int), 0, sub.shape[1] - 1)
    ri = np.clip(np.round(r - r0).astype(int), 0, sub.shape[0] - 1)
    out = sub[ri, ci].reshape(len(v), len(u), 3)
    inside = (c >= 0) & (c < nc) & (r >= 0) & (r < nr)
    out[~inside.reshape(len(v), len(u))] = 255
    return out


def env_path(name):
    path = os.environ.get(name)
    if not path:
        sys.exit(f"he_patch.py: set {name}; see make-he-tiles.md")
    if not os.path.isfile(path):
        sys.exit(f"he_patch.py: {name} is {path}, which is not a file")
    return path


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    he, alignment = env_path("XENPANC_HE"), env_path("XENPANC_HE_ALIGNMENT")
    x0, x1, y0, y1, res = map(float, sys.argv[1:6])
    img = he_patch(he, alignment, x0, x1, y0, y1, res)
    Image.fromarray(img).save(sys.argv[6], quality=90)
