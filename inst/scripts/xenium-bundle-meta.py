"""Collect the small, descriptive files of a 10x Xenium output bundle.

    python3 -I xenium-bundle-meta.py <bundle.zip> <outdir> [--max-mb 20] [--no-ome]
                             [--all-images] [--max-seek-gb 5]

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
  ome/<image>.xml        the OME-XML header (TIFF ImageDescription) of each
                         morphology_focus image, which names its channels;
                         --all-images adds the z-stack morphology.ome.tif
  ome/channels.tsv       image, channel index, name and purpose, and whether
                         the file itself holds that channel (a multi-file
                         OME-TIFF repeats every channel in every header)
  ome/tiff_tags.tsv      image size, bit depth, compression, tile size and
                         sub-IFD (pyramid) count, from each first IFD

Images are deflated inside the zip, so reaching byte k means inflating k
bytes, and 10x writes the description at the END of each file: reading a
2 GB focus image's header inflates 2 GB. The TIFF header says where the
directory and description are; an
image whose header lies beyond --max-seek-gb (default 5) is skipped and
noted, not scanned.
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
import struct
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


TAGS = {256: "width", 257: "length", 258: "bits", 259: "compression",
        277: "samples", 322: "tile_width", 323: "tile_length",
        330: "subifds", 339: "sample_format"}
COMPRESSION = {1: "none", 5: "LZW", 7: "JPEG", 8: "deflate",
               34712: "JPEG 2000", 34933: "JPEG 2000 (Aperio)",
               50000: "zstd", 50001: "webp"}
# type code -> (bytes per value, struct code)
TYPES = {1: (1, "B"), 2: (1, "B"), 3: (2, "H"), 4: (4, "I"), 7: (1, "B"),
         13: (4, "I"), 16: (8, "Q"), 18: (8, "Q")}


def read_at(zf, member, offset, n):
    """n bytes at offset in a member. A deflated member has to be inflated
    up to offset, so each call opens it afresh and reads forward."""
    with zf.open(member) as src:
        src.seek(offset)
        return src.read(n)


def tiff_first_ifd(zf, member, max_seek):
    """Tags of the first IFD and its ImageDescription, from the TIFF
    structure; None for the description if it lies beyond max_seek."""
    head = read_at(zf, member, 0, 16)
    bo = {b"II": "<", b"MM": ">"}.get(head[:2])
    if bo is None:
        return None, None, "not a TIFF"
    ver = struct.unpack(bo + "H", head[2:4])[0]
    big = ver == 43
    ifd = struct.unpack(bo + ("Q" if big else "I"),
                        head[8:16] if big else head[4:8])[0]
    if ifd > max_seek:
        return None, None, "first IFD at %.2f GB, beyond --max-seek-gb" % (
            ifd / 1e9)
    nfmt, nlen, esz = (("Q", 8, 20) if big else ("H", 2, 12))
    block = read_at(zf, member, ifd, nlen + 4096 * esz)
    n = struct.unpack(bo + nfmt, block[:nlen])[0]
    tags, desc_at = {}, None
    for k in range(n):
        e = block[nlen + k * esz: nlen + (k + 1) * esz]
        tag, typ = struct.unpack(bo + "HH", e[:4])
        cnt = struct.unpack(bo + ("Q" if big else "I"),
                            e[4:12] if big else e[4:8])[0]
        val = e[12:20] if big else e[8:12]
        if tag == 270:
            desc_at = (struct.unpack(bo + ("Q" if big else "I"), val)[0]
                       if cnt > len(val) else None, cnt, val)
        elif tag in TAGS and typ in TYPES:
            size, code = TYPES[typ]
            if cnt * size <= len(val):
                v = struct.unpack(bo + code * cnt, val[:cnt * size])
                tags[TAGS[tag]] = v[0] if cnt == 1 else cnt
            else:
                tags[TAGS[tag]] = "%d values" % cnt
    if "compression" in tags:
        tags["compression"] = "%s (%s)" % (
            tags["compression"], COMPRESSION.get(tags["compression"], "?"))
    if desc_at is None:
        return tags, None, "no ImageDescription"
    off, cnt, val = desc_at
    if off is None:
        return tags, val[:cnt].decode("utf-8", "replace"), ""
    if off > max_seek:
        return tags, None, "description at %.2f GB, beyond --max-seek-gb" % (
            off / 1e9)
    return tags, read_at(zf, member, off, cnt).rstrip(b"\0").decode(
        "utf-8", "replace"), ""


def channel_rows(filename, xml):
    """One row per channel the XML names. A multi-file OME-TIFF repeats the
    whole description in every file; TiffData maps channels to files by
    UUID, and the root UUID is this file's, so in_this_file says which
    channel(s) the file itself holds ("" if the XML has no TiffData)."""
    root = re.search(r'<OME\b[^>]*\bUUID="([^"]*)"', xml)
    own = root.group(1) if root else None
    held = {}
    for td in re.finditer(r"<TiffData\b([^>]*)>(.*?)</TiffData>", xml, re.S):
        c = re.search(r'\bFirstC="(\d+)"', td.group(1))
        u = re.search(r"<UUID\b[^>]*>([^<]*)</UUID>", td.group(2))
        if c and u:
            held[int(c.group(1))] = u.group(1).strip() == own
    purpose = {}
    for a in re.finditer(r'<MapAnnotation\b[^>]*\bID="([^"]*)"[^>]*>(.*?)'
                         r"</MapAnnotation>", xml, re.S):
        v = re.search(r'<M\s+K="Purpose">([^<]*)</M>', a.group(2))
        if v:
            purpose[a.group(1)] = v.group(1)
    rows = []
    chans = re.finditer(r"<Channel\b([^>]*?)(/>|>(.*?)</Channel>)", xml, re.S)
    for n, c in enumerate(chans):
        nm = re.search(r'\bName="([^"]*)"', c.group(1))
        ref = re.search(r'<AnnotationRef\s+ID="([^"]*)"', c.group(3) or "")
        inf = "" if not held else ("yes" if held.get(n) else "no")
        rows.append((filename, n, nm.group(1) if nm else "",
                     purpose.get(ref.group(1), "") if ref else "", inf))
    return rows


def ome_files(zf, out, all_images, max_seek):
    imgs = [i for i in zf.infolist() if i.filename.endswith(".ome.tif")
            and (all_images or "morphology_focus" in i.filename)]
    rows, trows = [], []
    os.makedirs(os.path.join(out, "ome"), exist_ok=True)
    for m in imgs:
        print("  %s (%.2f GB)" % (m.filename, m.file_size / 1e9), flush=True)
        tags, xml, note = tiff_first_ifd(zf, m, max_seek)
        trows.append((m.filename, tags or {}, note))
        if xml is None:
            print("    skipped:", note)
            continue
        stem = m.filename.replace("/", "__")
        with open(os.path.join(out, "ome", stem + ".xml"), "w") as f:
            f.write(xml)
        rows.extend(channel_rows(m.filename, xml))
    with open(os.path.join(out, "ome", "channels.tsv"), "w") as f:
        f.write("image\tchannel\tname\tpurpose\tin_this_file\n")
        for r in rows:
            f.write("%s\t%d\t%s\t%s\t%s\n" % r)
    cols = list(TAGS.values())
    with open(os.path.join(out, "ome", "tiff_tags.tsv"), "w") as f:
        f.write("image\t" + "\t".join(cols) + "\tnote\n")
        for name, t, note in trows:
            f.write(name + "\t" + "\t".join(str(t.get(c, "")) for c in cols)
                    + "\t" + note + "\n")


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
                    help="skip the morphology image headers")
    ap.add_argument("--all-images", action="store_true",
                    help="also read the z-stack morphology.ome.tif header")
    ap.add_argument("--max-seek-gb", type=float, default=5,
                    help="skip an image whose header lies further in (GB)")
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
            ome_files(zf, a.outdir, a.all_images,
                      int(a.max_seek_gb * 1e9))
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
        f.write("max_mb %g, ome %s, all_images %s, max_seek_gb %g\n" % (
            a.max_mb, not a.no_ome, a.all_images, a.max_seek_gb))
    manifest(a.outdir)
    print("done in %.0f s: %s" % ((t1 - t0).total_seconds(), a.outdir))


if __name__ == "__main__":
    main()
