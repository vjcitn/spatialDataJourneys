"""Convert an unzipped Xenium bundle to a SpatialData Zarr store.

    python -I xenium-to-zarr.py <bundle dir> <out.zarr> <record.json>

Called by xenium-to-store.R, which does everything else (checksums,
extraction, validation, zipping). This is the only step that needs
Python: spatialdata-io's xenium() reader with its defaults, so the store
holds the table, transcripts, cell and nucleus boundaries and labels, and
the morphology_focus and morphology_mip images. Writes <out.zarr> and a
JSON record of the call, the software versions, timings and peak memory.
Refuses an existing output.
"""

import importlib.metadata as md
import json
import os
import platform
import resource
import sys
import time


def peak_rss_bytes():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r if sys.platform == "darwin" else r * 1024   # Linux reports KB


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    bundle, out, record = sys.argv[1:4]
    for p in (out, record):
        if os.path.exists(p):
            sys.exit("exists, will not overwrite: " + p)
    if not os.path.isfile(os.path.join(bundle, "experiment.xenium")):
        sys.exit("no experiment.xenium in " + bundle)

    import spatialdata_io

    versions = {}
    for p in ("spatialdata-io", "spatialdata", "zarr", "dask", "anndata",
              "xarray", "numpy", "pandas", "pyarrow", "tifffile"):
        try:
            versions[p] = md.version(p)
        except md.PackageNotFoundError:
            versions[p] = None

    t0 = time.time()
    sdata = spatialdata_io.xenium(bundle)
    t1 = time.time()
    print(sdata, flush=True)
    sdata.write(out)
    t2 = time.time()

    rec = {
        "call": "spatialdata_io.xenium(bundle)  # all defaults",
        "then": "sdata.write(out)",
        "versions": versions,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "read_s": round(t1 - t0, 1),
        "write_s": round(t2 - t1, 1),
        "peak_rss_bytes": peak_rss_bytes(),
        "elements": {kind: sorted(getattr(sdata, kind).keys())
                     for kind in ("images", "labels", "points", "shapes",
                                  "tables")},
    }
    with open(record, "w") as f:
        json.dump(rec, f, indent=2)
    print("wrote %s: read %.0f s, write %.0f s, peak RSS %.1f GB"
          % (out, rec["read_s"], rec["write_s"], rec["peak_rss_bytes"] / 1e9))


if __name__ == "__main__":
    main()
