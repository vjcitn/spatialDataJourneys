# ADR: Images in their own remote Zarr store, joined to a local SpatialData object

- **Status:** Proposed. Raised by Vince on 2026-12-28. Nothing decided.
- **Date:** 2026-12-28
- **Related:** `inst/scripts/make-XZBREAST5K.md` (why that store has no
  images), `inst/scripts/make-he-tiles.md` (the xenpanc H&E, kept outside
  any store), `cachedZarrStore()` in `R/store.R`, and the design
  constraints in `CLAUDE.md`.

## Terms and symbols

| Term | Meaning |
|---|---|
| store | A SpatialData Zarr directory tree: `zarr.json` at the root, then `images/`, `labels/`, `points/`, `shapes/`, `tables/`. Zarr v3 throughout. |
| element | One named entry of a store, e.g. `images/morphology_focus`. |
| `sd` | A `SpatialData` object in R (spatialdataR), from `readSpatialData(path)`. |
| core store | A store without images: table, points, shapes. `XZBREAST5K.zarr` is one; `xzbreast5kStore()` returns its path. |
| image store | A store with only an `images/` layer, possibly several image elements. |
| OME-NGFF | The OME Next-Generation File Format: the Zarr layout of a multiscale image, with `multiscales` metadata, axes and coordinate transformations. SpatialData images are OME-NGFF images. |
| multiscale | An image stored at several resolutions (levels), level 0 the full one. |
| chunk | The unit of a Zarr array read or written at once; on S3, one object, unless sharded. |
| shard | A Zarr v3 object holding many chunks with an index, so one object can serve many chunk reads by byte range. |
| S3 | The Amazon object-storage API. OSN (Open Storage Network, where `BiocXenZarr/` lives) and Cloudflare R2 both speak it. |
| `global` | The coordinate system a Xenium store's elements share; image pixels of 0.2125 µm (see `CLAUDE.md`). |
| focus images | The four `morphology_focus/morphology_focus_000N.ome.tif` files of a Xenium 3.0 bundle: one 2-D (focus-projected) channel each, DAPI and three segmentation stains, together one multi-file OME-TIFF. |
| z-stack | `morphology.ome.tif`, the 3-D DAPI image. |
| `B` | A size in bytes, given as log10(B) when B ≥ 10^6. |

## Context

The XZBREAST5K bundle (log10 B = 10.61) gave a core store of
log10 B = 9.72 (9.34 zipped), because the conversion with images ran out
of memory. The focus images left out are log10 B = 9.94 as OME-TIFF; the
z-stack another 10.39. The xenpanc H&E (log10 B = 9.29) is not in
XZARR either: the package ships two 250 µm JPEG crops of it and points
at the 10x URL for the rest.

So images are the bulk of every Xenium dataset, the part most often left
out, and the part most analyses here do not need: RCTD, SPLIT and the QC
functions read only the table, transcripts and boundaries. Views do need
them, and some questions do (does a call agree with the stain, the H&E?).

The question: keep the images in a separate Zarr store on S3 (OSN or R2),
and join them to the core store when wanted?

## Does it make sense?

Yes, with one qualification that shapes the whole design: **the
SpatialData format has no way for one store to refer to an element held
in another.** There is no link or "external element" in the spec, and
Zarr v3 has no symlinks. A Python `SpatialData` object can hold an image
backed lazily by another store (`is_self_contained()` reports exactly
this), but writing it copies the data. So the reference cannot live in
the store. It has to live in something next to it, and the join has to
happen at read time, in memory.

What makes it worth doing:

- **Images are optional to every analysis here.** The core store stays
  small enough to download whole and cache (`cachedZarrStore()`);
  images are read only for what is looked at.
- **Lazy remote reads match how images are used.** A view at one zoom
  reads one level of one region: a few chunks, not log10 B = 9.94.
  Downloading a whole zip, the current getter pattern, is the wrong shape
  for images.
- **Both sides already read S3.** Rarr 2.2 reads Zarr v3 on S3, sharded
  arrays included (`read_zarr_array(..., s3_client =)`). In Python,
  spatialdata 0.9's `read_zarr()` accepts a `UPath`, which can name a remote store.
- **Conversion becomes its own small job.** The image pass that ran out
  of memory can run alone, on a larger machine, once, and its result is
  published; nobody repeats the 41 GB download for images.
- **One image store can serve several core stores**, e.g. a re-segmented
  or relabelled version of the same section, as long as `global` is the
  same.

What argues against, or needs care:

- **Two things to keep in step.** The core store and the image store must
  share `global`. Nothing enforces it; a check at join time must.
- **No single file to hand someone.** Sharing an analysis then means
  sharing a core store plus a pointer, and the pointer must not rot.
- **Remote reading needs current software.** spatialdataR 1.0.0 /
  0.99.36 reads local stores only. Devel (after #296, 2026-12-05, with
  Rarr >= 2.3.11) reads a remote store over HTTPS. Python spatialdata
  0.9.0's `read_zarr()` refuses remote stores. See "What to find out",
  item 1.
- **Many objects.** The 5K focus image is 51,265 x 74,945 pixels per
  channel. Unsharded, at 1024 x 1024 chunks, level 0 of one channel is
  3,774 objects, 5,083 over all 9 levels, and 20,332 for the four
  channels. That is fine for S3, but slow to upload object by object and
  unpleasant as a zip. Sharding cuts it to hundreds.
- **The converted store will be bigger than the TIFFs.** Uncompressed,
  the four channels at level 0 are log10 B = 10.49. 10x's JPEG 2000 brings
  them to log10 B = 9.94. Blosc/Zstd is lossless and generally compresses
  16-bit fluorescence less well; the size has to be measured.
- **Not every codec is everywhere.** If the image store uses a codec
  Rarr lacks, R cannot read it. Use the defaults spatialdata writes
  (Blosc/Zstd), which Rarr reads, and test on both sides.

## Proposal

### 1. The image store is itself a SpatialData store

Written by the same reader as the core store, with every layer but images
off, so it carries the same coordinate systems and transforms:

```python
sdata = spatialdata_io.xenium(
    "<unzipped bundle>",
    cells_boundaries=False, nucleus_boundaries=False,
    transcripts=False, cells_as_circles=False, cells_labels=False,
    nucleus_labels=False, cells_table=False,
    morphology_focus=True, morphology_mip=False, aligned_images=False,
)
sdata.write("XZBREAST5K_images.zarr")
```

(Argument names to be checked against spatialdata-io 0.7.2, the version
that wrote the core store.) A separate H&E, with its alignment matrix,
can be added as another image element with an affine transform to
`global`, as `make-he-tiles.md` does by hand for xenpanc.

The alternative is to read the OME-TIFFs in place through a virtual Zarr
(kerchunk, VirtualiZarr, tifffile's Zarr view), which avoids the
conversion but keeps 10x's codec. The headers settle this: the 5K focus
images and the HER2+ Rep1 images are all JPEG 2000 (TIFF compression
34712), 1024 x 1024 tiles. Rarr cannot decode JPEG 2000, so R would be shut
out. **Rejected for R; convert.** A Python-only viewer could still read
the TIFFs in place through tifffile and imagecodecs.

The z-stack is left out unless someone needs 3-D: it is 2.8 times the
focus images and nothing here uses z.

### 2. The reference lives in a small manifest beside the core store

Since the store cannot point to the image store, a JSON manifest does:

```json
{
  "core": {"url": ".../BiocXenZarr/xzbr5k.zip", "md5": "a8214593..."},
  "images": [
    {"url": "s3://bir190004-bucket01/BiocXenZarr/xzbr5k_images.zarr",
     "endpoint": "https://mghp.osn.xsede.org",
     "version": "2026-12-28",
     "elements": ["morphology_focus"],
     "coordinate_system": "global",
     "check": {"zarr.json": "<md5>", "images/morphology_focus/zarr.json": "<md5>"}}
  ]
}
```

The image store's URL includes a version and is never overwritten in
place; a new conversion gets a new path. Checksums of the metadata files
make a silent change detectable without reading the chunks.

Whether the manifest lives in the package (`inst/extdata/stores/`), on
OSN beside the zip, or in the core store's root `zarr.json` attributes
(a custom key, invisible to readers that do not know it) is open
question 1.

### 3. The join happens in R, in one function

A getter in the style of `xzbreast5kStore()`, or an argument to it,
returns the core store path as now; a second function opens the
images and attaches them:

```r
sd <- readSpatialData(xzbreast5kStore())       # local, cached
sd <- withRemoteImages(sd, manifest = "xzbreast5k")   # proposed
images(sd)                                     # now lists morphology_focus
```

`withRemoteImages()` would read each manifest entry with `readImage()`
on the remote path, check that the element's transform to the named
coordinate system matches what the core store expects, and add it with
`image(sd, name) <- img`. It changes an object, so it records one
`.step()` with the URL, version and element names. No new class: the
result is a `SpatialData` object whose image arrays happen to be remote
`ZarrArray`s.

Caching is chunk-level and optional: either no cache (each read goes to
S3) or a local chunk cache keyed by URL. BiocFileCache is file-level
and fits the core zip, not image chunks. Whether to offer a "mirror"
that downloads the whole image store once is open question 4.

This needs devel spatialdataR (see item 1 below); with 1.0.0 the
function would have to open each level with `ZarrArray()` itself.

Python gets the same manifest and a short function in
`inst/scripts/viz/` that does the join, so `section_view.py` can show
the stain under the calls. In spatialdata 0.9.0 that means
`read_zarr()` on the core store and the private `_read_multiscale()` on
the remote element, since `read_zarr()` refuses remote stores.

## What to find out before deciding

1. ~~Does `readImage()` read a remote store?~~ Answered 2026-12-28.
   - **Test store:** `BiocXenZarr/test/rep1_focus_l2.zarr` on OSN, 85 MB
     in 102 files. It holds the HER2+ Rep1 DAPI focus image from TIFF
     level 2 down: 6 levels, scale0 6,444 x 8,854, with a Scale of
     4.00031 x 4.0 to "global". It was made with `focus-to-zarr.py
     --from-level 2` and checked with `rclone check` (0 differences).
   - **Rarr 2.2.2** reads an HTTPS URL as is, both
     `read_zarr_attributes()` and `read_zarr_array()`. The `s3://` form
     with an anonymous paws client failed with "no metadata files"; that
     client configuration was not explored further, since HTTPS works.
     `ZarrArray()` also reads an HTTPS level directly.
   - **spatialdataR devel** (GitHub HelenaLC/spatialdataR at
     `5d68fd0`, Rarr 2.3.17) reads the store over HTTPS with no change:
     - `readSpatialData(url)` finds the image element;
     - `readImage()` returns all 6 levels and the transform, both
       identical to the local copy's;
     - a level-0 tile is identical to the local copy;
     - `image(sd, "remote_focus") <- im` joins it to a local object.

     The fix is "Fix reading on S3" (#296, 2026-12-05):
     `.validate_multiscales_paths()` checks each level through Rarr's
     S3 client, which parses the OSN HTTPS URL into bucket and key. No
     upstream change is needed.
   - **spatialdataR 0.99.36** (the installed release-era build), for the
     record:
     - `readSpatialData(url)` silently returns an empty object, since it
       finds elements with `list.dirs()`;
     - `readImage(url)` stops with "metadata does not match the names
       of Zarr arrays", since its `.validate_multiscales_paths()`
       checks the level paths with `list.files()`;
     - with that function patched in the session, `readImage()` reads
       the element and `image<-` joins it.
   - **Python spatialdata 0.9.0:**
     - `read_zarr()` rejects remote stores. A URL string or UPath fails
       in `_resolve_zarr_store()` (`FsspecStore` is given `fs` twice). A
       ready-made `FsspecStore` fails with "requires a local zarr store".
     - The private `_read_multiscale(url, "image", CurrentRasterFormat())`
       reads the element, with its transform, and the pixels match.
     - `sdata.images[name] = img` and the `SpatialData(images=...)`
       constructor both accept it. Only printing the object fails, when
       its display resolves backing files over HTTP.
     - The VM has 0.9.1a1, which was not tried.
   - **Note:** `/usr/local/bin/curl` on the development Mac rejects
     OSN's certificate (an SSL.com 2022 root missing from its bundle).
     `/usr/bin/curl`, R and Python accept it. The chain OSN serves is
     correct.
2. Read times from OSN (development Mac, home network, 2026-12-28):

   | reader | operation | time |
   |---|---|---|
   | spatialdataR (0.99.36 patched; devel the same) | `readImage()`, metadata of all 6 levels | 1.8 s |
   | spatialdataR | whole coarsest level, 201 x 276 | 0.2 s |
   | spatialdataR | one 1024 x 1024 chunk at scale0 | 0.7 s (devel 0.5 s) |
   | spatialdataR | 2048 x 2048 (4 chunks) at scale0 | 1.5 s |
   | Python | `_read_multiscale()`, metadata | 0.4 s |
   | Python | one 1024 x 1024 chunk at scale0 | 0.26 s |

   R2 is not tested, and neither is anything from the Jetstream2 VM.
3. ~~The focus images' codec, tile size and pyramid.~~ Answered
   2026-12-28: JPEG 2000, 1024 x 1024 tiles, 9 levels, one channel per
   file (DAPI, boundary, interior RNA, interior protein). See
   `make-XZBREAST5K.md`.
4. ~~Peak memory of the image-only conversion.~~ Answered 2026-12-28.
   `inst/scripts/images/focus-to-zarr.py` copies 10x's own pyramid level
   by level, one TIFF tile per output chunk, instead of letting
   spatialdata downsample from level 0. Peak memory follows the worker
   count, not the image size:

   | input | pixels | workers | wall time | peak RSS | output |
   |---|---|---|---|---|---|
   | HER2+ Rep1 focus (laptop) | 1 x 25,778 x 35,416, 8 levels | 4 | 22 s | 0.45 GB | 1.3 GB |
   | 5K focus (Jetstream2 VM) | 4 x 51,265 x 74,945, 9 levels | 4 | 27.7 min | 0.46 GB | log10 B 10.29, 18,243 files |

   The 5K tiling gives 20,332 chunks over all levels and channels. About
   2,100 were not written, presumably because they are all zero: by
   default, Zarr 3 omits a chunk that holds only the fill value, and
   readers return the fill value for it. That count bears on the
   object-count cost of an upload to OSN or R2, and on open question 5
   (sharding).

   On Rep1 the pixels are identical to the TIFF's at every level checked,
   and spatialdataR `readImage()` reads all levels. The output is
   lossless zstd, about twice the JPEG 2000 size. On the VM the job
   averaged 1.14 cores of the 4 workers, against 3.7 on the laptop, so
   it was held back by something other than CPU: disk throughput or a
   lock in tifffile's multi-file reader. Not yet diagnosed. 16 GB is
   ample either way.
5. Whether spatialdata 0.9 writes sharded arrays, and whether the
   result opens in Rarr.

## Open questions

1. Where does the manifest live: in the package, on OSN, or in the core
   store's root attributes?
2. OSN or R2? OSN is where the data already is, and free to read; R2 has
   no egress fees and a CDN, and needs an account someone pays for.
3. Should `xzbreast5kStore()` gain an `images = TRUE` argument, or should
   joining stay a separate, explicit step?
4. Chunk cache, full mirror, or neither?
5. Sharded or not? Fewer objects versus a feature Rarr has only recently
   supported for reading, and writing support that is not yet there.
6. Does the same pattern apply to xenpanc (H&E and focus images) and
   HER2+ (whose store already holds its images), so that every store is
   a core store plus image stores?
7. Upstream: is a store-to-store reference worth proposing to the
   SpatialData format (scverse), with Vince as a spatialdataR co-author?
   Until it exists, the manifest is the reference.
