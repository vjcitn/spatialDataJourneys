"""Compose the screencast: title card, the R session typed out from the
output capture.R recorded, the napari frames from section_view.py --tour,
an end card; 1920x1080 PNGs, then H.264 at 24 fps.

    python compose.py WORKDIR out.mp4

WORKDIR holds session.json and frames/ (with captions.json); the composed
PNGs go to WORKDIR/composed. Needs pillow and imageio-ffmpeg (which
bundles ffmpeg). Fonts are macOS system fonts.
"""
import glob, json, os, subprocess, sys
from PIL import Image, ImageDraw, ImageFont
import imageio_ffmpeg

sp, out_mp4 = sys.argv[1], sys.argv[2]
W, H, FPS, CAP = 1920, 1080, 12, 96
mono = ImageFont.truetype("/System/Library/Fonts/Menlo.ttc", 24)
sans = ImageFont.truetype("/System/Library/Fonts/HelveticaNeue.ttc", 30)
big = ImageFont.truetype("/System/Library/Fonts/HelveticaNeue.ttc", 56)
mid = ImageFont.truetype("/System/Library/Fonts/HelveticaNeue.ttc", 34)
BG, FG, OUT, PROMPT, COMMENT = "#1d1f21", "#f0f0f0", "#c5c8c6", "#81a2be", "#8fbf6f"
od = os.path.join(sp, "composed"); os.makedirs(od, exist_ok=True)
for f in glob.glob(os.path.join(od, "*.png")): os.remove(f)
n = [0]

def emit(img, k=1):
    for _ in range(k):
        img.save(os.path.join(od, "c%05d.png" % n[0])); n[0] += 1

def caption(d, text):
    d.rectangle([0, H - CAP, W, H], fill="#000000")
    d.text((W // 2, H - CAP // 2), text, font=sans, fill="#ffffff", anchor="mm")

def card(lines, secs):
    im = Image.new("RGB", (W, H), BG); d = ImageDraw.Draw(im)
    y = H // 2 - 40 * (len(lines) - 1)
    for i, (t, f) in enumerate(lines):
        d.text((W // 2, y), t, font=f, fill=FG if i == 0 else OUT, anchor="mm"); y += 90
    emit(im, int(secs * FPS))

card([("spatialDataJourneys: RCTD calls on a Xenium PDAC section", big),
      ("the data structures in R, then the calls in napari at every scale", mid)], 3.5)

## R session
caps = ["R: the package, spatialdataR, SingleCellExperiment",
        "xenpancStore(): the 10x Xenium PDAC section as a SpatialData (Zarr) store",
        "Images, segmentation labels, 20.7 M transcripts, cell shapes, and a table",
        "The table: a SingleCellExperiment, 380 genes x 235,099 cells",
        "xenpancResult(): the RCTD fit, same class, the calls added as columns",
        "RCTD's class for each fitted cell",
        "Type weights per cell: a matrix column of colData",
        "The type profiles RCTD used in tile t04_01, after its platform-effect adjustment",
        "RUNX3 favours T cells: the comparison the viewer shows for each transcript",
        "A copy of the store, with 14 rctd_* columns written back by spatialdataR's writeTable()",
        "The calls as stored: confident types, then uncertain, rejected, not fitted",
        "section_tx.R: every transcript's role in the call, precomputed once (17 s)",
        "Partitioned in 250 µm bands of y, so the viewer reads only what is on screen"]
sess = json.load(open(os.path.join(sp, "session.json")))
assert len(sess) == len(caps)
LH, X0, Y0 = 33, 70, 40
maxlines = (H - CAP - 2 * Y0) // LH
buf = []  # (segments) per line: list of (text, colour)

def cmd_line(c):
    i = c.find("  #")
    return [("> ", PROMPT), (c if i < 0 else c[:i], FG)] + ([] if i < 0 else [(c[i:], COMMENT)])

def draw(cap):
    im = Image.new("RGB", (W, H), BG); d = ImageDraw.Draw(im)
    for r, segs in enumerate(buf[-maxlines:]):
        x = X0
        for t, col in segs:
            d.text((x, Y0 + r * LH), t, font=mono, fill=col); x += d.textlength(t, font=mono)
    caption(d, cap)
    return im

for e, cap in zip(sess, caps):
    full = cmd_line(e["cmd"])
    text = "".join(t for t, _ in full[1:])
    buf.append([("> ", PROMPT)])
    step = 5  # characters per frame: 60 per second
    for k in range(step, len(text) + step, step):
        shown, left = [("> ", PROMPT)], k
        for t, col in full[1:]:
            if left <= 0: break
            shown.append((t[:left], col)); left -= len(t)
        buf[-1] = shown
        emit(draw(cap))
    buf[-1] = full
    emit(draw(cap), 2)
    outl = [l for l in e["out"]]
    for l in outl:
        buf.append([(l, OUT)])
    hold = 0.6 if not outl else min(3.2, 1.3 + 0.1 * len(outl))
    emit(draw(cap), int(hold * FPS))

## napari tour
tour = json.load(open(os.path.join(sp, "frames", "captions.json")))
frames = sorted(glob.glob(os.path.join(sp, "frames", "f*.png")))
assert len(frames) == len(tour["captions"])
avail = H - CAP
for f, cap in zip(frames, tour["captions"]):
    src = Image.open(f).convert("RGB")
    s = min(W / src.width, avail / src.height)
    src = src.resize((int(src.width * s), int(src.height * s)), Image.LANCZOS)
    im = Image.new("RGB", (W, H), "#262930")
    im.paste(src, ((W - src.width) // 2, (avail - src.height) // 2))
    caption(ImageDraw.Draw(im), cap)
    emit(im)

card([("Scripts: inst/scripts/viz in github.com/vjcitn/spatialDataJourneys", mid),
      ("recipe: make-section-view.md · viewer: runsec.sh", mid)], 3.0)

print("frames", n[0], "seconds", n[0] / FPS)
subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), "-y", "-loglevel", "error", "-framerate", str(FPS),
                "-i", os.path.join(od, "c%05d.png"), "-c:v", "libx264", "-pix_fmt", "yuv420p",
                "-crf", "20", "-r", "24", "-movflags", "+faststart", out_mp4], check=True)
print("wrote", out_mp4, os.path.getsize(out_mp4) // 1024, "KB")
