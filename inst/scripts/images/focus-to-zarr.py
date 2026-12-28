"""Write a Xenium bundle's morphology_focus images as an image-only SpatialData store.

    python -I focus-to-zarr.py <morphology_focus dir> <out.zarr>
           [--name morphology_focus] [--workers 4] [--levels N]
           [--from-level K]

The input is a directory holding the focus image of a Xenium bundle:
for Xenium Onboard Analysis >= 2.0 the unzipped `morphology_focus/`,
one multi-file OME-TIFF with a 2-D uint16 channel per file (in 3.0: DAPI,
boundary, interior RNA, interior protein); for 1.x, a directory holding
just `morphology_focus.ome.tif` (DAPI only). The
output is a SpatialData store (Zarr v3) holding one image element,
`images/<name>`, with dims (c, y, x), the channel names from the OME-XML,
and an Identity transform to "global", as `spatialdata_io.xenium()` gives
its images, so it lines up with a core store written by that reader.

Memory is bounded by the number of workers, not the image size:

- The pyramid is not recomputed. Each TIFF already holds one (1024 x 1024
  JPEG 2000 tiles, 9 levels for the 5K breast section); every level is read
  lazily through tifffile's Zarr view and written as its own level. The
  levels share no dask tasks, so spatialdata's single compute over all
  levels holds only the chunks in flight. Letting spatialdata downsample
  instead chains every level back to level 0 in one graph.
- Output chunks equal the TIFF tiles, so each task decodes one tile.

The level shapes are 10x's; spatialdata derives each level's scale from its
shape relative to level 0. The output is written to <out.zarr>.partial and
renamed when complete. Needs the Zarr-v3 stack in
inst/scripts/viz/requirements.txt (spatialdata, tifffile, imagecodecs).
Run with python -I, from outside the input directory.

--from-level K drops the K largest levels: the store's scale0 is the
TIFF's level K, and its transform to "global" is the Scale from level K
back to level 0, so it still overlays the core store in full-resolution
pixels. This makes small stores for testing, or previews.
"""

import argparse
import os
import re
import sys
import time

import dask
import dask.array as da
import tifffile
import xarray as xr
import zarr

from spatialdata import SpatialData
from spatialdata.models import Image2DModel
from spatialdata.transformations import Identity, Scale, set_transformation


def channel_map(path):
    """(channel index, name) of every channel the OME-XML names, and the
    file name TiffData maps each channel to (by UUID)."""
    with tifffile.TiffFile(path) as tf:
        xml = tf.ome_metadata
    if not xml:
        sys.exit("no OME-XML in " + path)
    names = [re.search(r'\bName="([^"]*)"', c.group(0)).group(1)
             for c in re.finditer(r"<Channel\b[^>]*>", xml)]
    files = {}
    for td in re.finditer(r"<TiffData\b([^>]*)>(.*?)</TiffData>", xml, re.S):
        c = re.search(r'\bFirstC="(\d+)"', td.group(1))
        f = re.search(r'FileName="([^"]*)"', td.group(2))
        if c and f:
            files[int(c.group(1))] = f.group(1)
    return names, files


def level_array(path, level):
    store = tifffile.imread(path, aszarr=True, level=level)
    z = zarr.open_array(store, mode="r")
    return da.from_zarr(z, chunks=z.chunks)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("focus_dir")
    ap.add_argument("out")
    ap.add_argument("--name", default="morphology_focus")
    ap.add_argument("--workers", type=int, default=4,
                    help="dask threads; peak memory grows with this")
    ap.add_argument("--levels", type=int, default=None,
                    help="write only the first N pyramid levels (testing)")
    ap.add_argument("--from-level", type=int, default=0,
                    help="skip the K largest levels; scale0 is TIFF level K")
    a = ap.parse_args()

    out = os.path.abspath(a.out)
    part = out + ".partial"
    for p in (out, part):
        if os.path.exists(p):
            sys.exit("exists, will not overwrite: " + p)
    tifs = sorted(f for f in os.listdir(a.focus_dir) if f.endswith(".ome.tif"))
    if not tifs:
        sys.exit("no .ome.tif in " + a.focus_dir)

    names, files = channel_map(os.path.join(a.focus_dir, tifs[0]))
    if sorted(files) != list(range(len(names))):
        # Xenium 1.x: one file, bare <TiffData/>, every channel inside it
        if len(tifs) != 1:
            sys.exit("TiffData does not map every channel to a file, and "
                     "there are %d .ome.tif files" % len(tifs))
        files = {c: tifs[0] for c in range(len(names))}
    paths = [os.path.join(a.focus_dir, files[c]) for c in range(len(names))]
    for p in paths:
        if not os.path.exists(p):
            sys.exit("channel file missing: " + p)

    # tifffile follows TiffData UUIDs, so opening the first file of a
    # multi-file OME-TIFF gives all channels as one (c, y, x) series. If it
    # does not (axes YX), read the files one by one and stack them.
    with tifffile.TiffFile(paths[0]) as tf:
        s = tf.series[0]
        axes, shapes, dtype = s.axes, [lv.shape for lv in s.levels], s.dtype
    one_channel = axes == "YX" and len(names) == 1
    if (axes == "CYX" and shapes[0][0] == len(names)) or one_channel:
        per_file = False
    elif axes == "YX" and len(set(files.values())) == len(names):
        per_file = True
        for p in paths[1:]:
            with tifffile.TiffFile(p) as tf:
                if [lv.shape for lv in tf.series[0].levels] != shapes:
                    sys.exit("pyramid shapes differ between files: " + p)
    else:
        sys.exit("unexpected series axes %s, shape %s" % (axes, shapes[0]))
    n_levels = min(len(shapes), a.levels) if a.levels else len(shapes)
    k0 = a.from_level
    if not 0 <= k0 < n_levels:
        sys.exit("--from-level must be in [0, %d)" % n_levels)
    print("channels:", ", ".join("%d %s <- %s" % (c, names[c], files[c])
                                 for c in range(len(names))))
    print("series %s, %d levels, level 0 %s %s, read %s" % (
        axes, len(shapes), shapes[0], dtype,
        "file by file" if per_file else "as one series"))

    tree = {}
    for k in range(k0, n_levels):
        if per_file:
            arr = da.stack([level_array(p, k) for p in paths])
        else:
            arr = level_array(paths[0], k)
            if one_channel:
                arr = arr[None]
        tree["scale%d" % (k - k0)] = xr.Dataset({"image": xr.DataArray(
            arr, dims=("c", "y", "x"), coords={"c": names})})
    img = xr.DataTree.from_dict(tree)
    if k0 == 0:
        to_global = Identity()
    else:
        sy = shapes[0][-2] / shapes[k0][-2]
        sx = shapes[0][-1] / shapes[k0][-1]
        to_global = Scale([sy, sx], axes=("y", "x"))
        print("scale0 = TIFF level %d %s, Scale (y, x) to global %.6f %.6f"
              % (k0, shapes[k0], sy, sx))
    set_transformation(img, {"global": to_global}, set_all=True)
    Image2DModel().validate(img)

    sd = SpatialData(images={a.name: img})
    t0 = time.time()
    with dask.config.set(scheduler="threads", num_workers=a.workers):
        sd.write(part)
    os.rename(part, out)
    print("wrote %s in %.0f s" % (out, time.time() - t0))


if __name__ == "__main__":
    main()
