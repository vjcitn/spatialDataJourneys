"""Collect the small, descriptive files of a 10x Xenium output bundle.

    python3 -I xenium-bundle-meta.py <bundle.zip> <outdir> [--max-mb 20]

Reads the bundle zip in place; it never unzips the images, the transcripts
or the matrices. Standard library only. Writes into <outdir>:

  zip_listing.tsv        every member: name, size, compressed size, CRC-32, date
  top/                   the small top-level files: experiment.xenium,
                         metrics_summary.csv, gene_panel.json,
                         analysis_summary.html
  tars/<name>.tsv        the full listing of each .tar.gz member (analysis,
                         aux_outputs, cell_feature_matrix)
  tars/<name>/...        the text-like files inside each tar that are at
                         most --max-mb MB (csv, json, txt, html, ...)
  ome/<image>.xml        the OME-XML header of each morphology image, which
                         names its channels; found by scanning the image
                         stream, so a header written at the end of a large
                         file takes as long as decompressing it
  ome/channels.tsv       image, channel index, channel name, from those headers
  manifest.tsv           every file written, with its size and MD5
  README.txt             how and when this was made

Then zip <outdir> and send it on. Nothing is written outside <outdir>.
"""

import argparse
import datetime
import hashlib
import os
import platform
import re
import sys
import tarfile
import zipfile

TOP = ["experiment.xenium", "metrics_summary.csv", "gene_panel.json",
       "analysis_summary.html"]
TEXT_EXT = (".csv", ".tsv", ".json", ".txt", ".html", ".xml", ".xenium",
            ".log", ".yaml", ".yml", ".md")
CHUNK = 16 * 2**20


def safe_join(root, name):
    """Join a member name under root, refusing absolute or '..' paths."""
    path = os.path.normpath(os.path.join(root, name))
    if not path.startswith(os.path.abspath(root) + os.sep):
        raise ValueError("unsafe member name: " + name)
    return path


def copy_stream(src, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as out:
        while True:
            b = src.read(CHUNK)
            if not b:
                break
            out.write(b)


def find_member(zf, base):
    """The member whose name is base, at the top or under one directory."""
    hits = [i for i in zf.infolist()
            if i.filename == base or i.filename.endswith("/" + base)]
    return min(hits, key=lambda i: i.filename.count("/")) if hits else None


def listing(zf, out):
    with open(os.path.join(out, "zip_listing.tsv"), "w") as f:
        f.write("name\tsize\tcompressed\tcrc32\tdate\n")
        for i in zf.infolist():
            d = "%04d-%02d-%02d %02d:%02d:%02d" % i.date_time
            f.write("%s\t%d\t%d\t%08x\t%s\n" % (i.filename, i.file_size,
                                               i.compress_size, i.CRC, d))


def top_files(zf, out):
    got = []
    for base in TOP:
        m = find_member(zf, base)
        if m is None:
            print("  not in bundle:", base)
            continue
        with zf.open(m) as src:
            copy_stream(src, os.path.join(out, "top", base))
        got.append(base)
    return got


def tar_members(zf, out, max_bytes):
    tars = [i for i in zf.infolist() if i.filename.endswith(".tar.gz")]
    for t in tars:
        name = os.path.basename(t.filename)[:-len(".tar.gz")]
        print("  %s (%.2f GB)" % (t.filename, t.file_size / 1e9))
        root = os.path.abspath(os.path.join(out, "tars", name))
        os.makedirs(root, exist_ok=True)
        n_kept = 0
        with zf.open(t) as raw, \
                tarfile.open(fileobj=raw, mode="r|gz") as tf, \
                open(os.path.join(out, "tars", name + ".tsv"), "w") as lst:
            lst.write("name\tsize\ttype\tkept\n")
            for m in tf:
                kept = (m.isfile() and m.size <= max_bytes
                        and m.name.lower().endswith(TEXT_EXT))
                kind = "file" if m.isfile() else "dir" if m.isdir() else "other"
                lst.write("%s\t%d\t%s\t%s\n" % (m.name, m.size, kind,
                                                "yes" if kept else "no"))
                if kept:
                    src = tf.extractfile(m)
                    copy_stream(src, safe_join(root, m.name))
                    n_kept += 1
        print("    kept %d text file(s) of at most %d MB" %
              (n_kept, max_bytes // 2**20))


def ome_header(zf, member):
    """Scan an image stream for its OME-XML block; return it as text."""
    start, end = b"<OME", b"</OME>"
    buf, seen = b"", 0
    with zf.open(member) as src:
        while True:
            b = src.read(CHUNK)
            if not b:
                return None
            seen += len(b)
            buf += b
            i = buf.find(start)
            if i >= 0:
                j = buf.find(end, i)
                if j >= 0:
                    # include the XML declaration if it precedes the block
                    k = buf.rfind(b"<?xml", max(0, i - 200), i)
                    return buf[k if k >= 0 else i:j + len(end)].decode(
                        "utf-8", "replace")
                buf = buf[i:]          # keep the open block, drop the rest
            else:
                buf = buf[-len(start):]


def ome_files(zf, out):
    imgs = [i for i in zf.infolist() if i.filename.endswith(".ome.tif")]
    rows = []
    os.makedirs(os.path.join(out, "ome"), exist_ok=True)
    for m in imgs:
        print("  %s (%.2f GB)" % (m.filename, m.file_size / 1e9), flush=True)
        xml = ome_header(zf, m)
        stem = m.filename.replace("/", "__")
        if xml is None:
            print("    no OME-XML block found")
            continue
        with open(os.path.join(out, "ome", stem + ".xml"), "w") as f:
            f.write(xml)
        for n, c in enumerate(re.finditer(r"<Channel\b[^>]*>", xml)):
            nm = re.search(r'\bName="([^"]*)"', c.group(0))
            rows.append((m.filename, n, nm.group(1) if nm else ""))
    with open(os.path.join(out, "ome", "channels.tsv"), "w") as f:
        f.write("image\tchannel\tname\n")
        for r in rows:
            f.write("%s\t%d\t%s\n" % r)


def manifest(out):
    rows = []
    for d, _, files in os.walk(out):
        for fn in files:
            p = os.path.join(d, fn)
            h = hashlib.md5()
            with open(p, "rb") as f:
                for b in iter(lambda: f.read(CHUNK), b""):
                    h.update(b)
            rows.append((os.path.relpath(p, out), os.path.getsize(p),
                         h.hexdigest()))
    with open(os.path.join(out, "manifest.tsv"), "w") as f:
        f.write("file\tsize\tmd5\n")
        for r in sorted(rows):
            f.write("%s\t%d\t%s\n" % r)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("bundle")
    ap.add_argument("outdir")
    ap.add_argument("--max-mb", type=float, default=20,
                    help="largest text file kept from inside a tar (MB)")
    ap.add_argument("--no-ome", action="store_true",
                    help="skip scanning the morphology images")
    a = ap.parse_args()
    if os.path.exists(a.outdir) and os.listdir(a.outdir):
        sys.exit("outdir exists and is not empty: " + a.outdir)
    os.makedirs(a.outdir, exist_ok=True)
    t0 = datetime.datetime.now(datetime.timezone.utc)
    with zipfile.ZipFile(a.bundle) as zf:
        print("listing", flush=True)
        listing(zf, a.outdir)
        print("top-level files", flush=True)
        top_files(zf, a.outdir)
        print("tar members", flush=True)
        tar_members(zf, a.outdir, int(a.max_mb * 2**20))
        if not a.no_ome:
            print("OME-XML headers", flush=True)
            ome_files(zf, a.outdir)
    t1 = datetime.datetime.now(datetime.timezone.utc)
    with open(os.path.join(a.outdir, "README.txt"), "w") as f:
        f.write("Made by xenium-bundle-meta.py (spatialDataJourneys "
                "inst/scripts)\n")
        f.write("bundle: %s, %d bytes\n" % (os.path.basename(a.bundle),
                                           os.path.getsize(a.bundle)))
        f.write("started %s, finished %s (UTC)\n" % (t0.isoformat(
            timespec="seconds"), t1.isoformat(timespec="seconds")))
        f.write("python %s on %s\n" % (platform.python_version(),
                                       platform.system()))
        f.write("max_mb %g, ome %s\n" % (a.max_mb, not a.no_ome))
    manifest(a.outdir)
    print("done in %.0f s: %s" % ((t1 - t0).total_seconds(), a.outdir))


if __name__ == "__main__":
    main()
