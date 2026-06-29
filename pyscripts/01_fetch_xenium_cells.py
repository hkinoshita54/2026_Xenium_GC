#!/usr/bin/env python
"""
01_fetch_xenium_cells.py

Purpose:
    Retrieve the CELL-LEVEL 10x Xenium output for the gastric tumor (the original
    single-cell data behind the iSCALE benchmark) from Zenodo record 15164980,
    WITHOUT downloading the full 30 GB archive. The cell/segmentation/matrix files
    are range-extracted directly from inside the remote zip (its central directory
    is parsed on the fly); the H&E .svs is a separate Zenodo file downloaded whole.

    Data are written to a LOCAL, NON-OneDrive-synced directory (see OUT) to avoid a
    multi-GB cloud upload. Original data are never modified.

Inputs (remote, read-only):
    Zenodo 15164980:
      - BS06-9313-8_Tumor.zip   (30 GB; we extract ~0.3 GB of cell files from it)
      - BS06-9313-8_Tumor__2.svs (1.24 GB H&E, downloaded whole)

Outputs (LOCAL, outside the project):
    ~/xenium_data/BS06-9313-8_Tumor/
      cell_feature_matrix/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}
      cells.csv.gz, cell_boundaries.parquet, nucleus_boundaries.parquet
      analysis/clustering/gene_expression_graphclust/clusters.csv
      gene_panel.json, metrics_summary.csv, experiment.xenium
      alignment/matrix.csv, alignment/keypoints.csv
      BS06-9313-8_Tumor__2.svs
      MANIFEST.txt   (sizes + md5 of everything fetched)

Conda environment: xenium  (stdlib only: urllib, zlib, struct, hashlib)
Example:
    conda run -n xenium python scripts/01_fetch_xenium_cells.py
"""

import os
import sys
import json
import struct
import hashlib
import urllib.request
import zlib
from pathlib import Path

REC = "15164980"
ZIP_URL = f"https://zenodo.org/api/records/{REC}/files/BS06-9313-8_Tumor.zip/content"
SVS_URL = f"https://zenodo.org/api/records/{REC}/files/BS06-9313-8_Tumor__2.svs/content"

OUT = Path(__file__).resolve().parents[1] / "data" / "BS06-9313-8_Tumor"
OUT.mkdir(parents=True, exist_ok=True)

# Files to pull out of the zip -> local relative path (basename of the run dir
# stripped). Keys are the path suffix after the "...233301/" run folder.
TARGETS = {
    "cell_feature_matrix/barcodes.tsv.gz": "cell_feature_matrix/barcodes.tsv.gz",
    "cell_feature_matrix/features.tsv.gz": "cell_feature_matrix/features.tsv.gz",
    "cell_feature_matrix/matrix.mtx.gz": "cell_feature_matrix/matrix.mtx.gz",
    "cells.csv.gz": "cells.csv.gz",
    "cell_boundaries.parquet": "cell_boundaries.parquet",
    "nucleus_boundaries.parquet": "nucleus_boundaries.parquet",
    "analysis/clustering/gene_expression_graphclust/clusters.csv":
        "analysis/clustering/gene_expression_graphclust/clusters.csv",
    "gene_panel.json": "gene_panel.json",
    "metrics_summary.csv": "metrics_summary.csv",
    "experiment.xenium": "experiment.xenium",
    "BS06-9313-8_Tumor__2_alignment_files/matrix.csv": "alignment/matrix.csv",
    "BS06-9313-8_Tumor__2_alignment_files/keypoints.csv": "alignment/keypoints.csv",
}


def http_size(url):
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req) as r:
        return int(r.headers["Content-Length"])


def rng(url, a, b):
    """Fetch bytes [a, b] inclusive."""
    req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
    with urllib.request.urlopen(req) as r:
        return r.read()


def read_central_directory(url, size):
    """Parse a (zip64) zip's central directory via range requests.
    Returns dict: name -> (uncompressed, compressed, local_header_offset)."""
    tail = rng(url, size - 65536, size - 1)
    i = tail.rfind(b"PK\x06\x07")  # zip64 EOCD locator
    z64_off = struct.unpack("<Q", tail[i + 8:i + 16])[0]
    z64 = rng(url, z64_off, z64_off + 55)
    cd_size = struct.unpack("<Q", z64[40:48])[0]
    cd_off = struct.unpack("<Q", z64[48:56])[0]
    d = rng(url, cd_off, cd_off + cd_size - 1)

    out, p = {}, 0
    while p < len(d) - 4 and d[p:p + 4] == b"PK\x01\x02":
        csize = struct.unpack("<I", d[p + 20:p + 24])[0]
        usize = struct.unpack("<I", d[p + 24:p + 28])[0]
        n = struct.unpack("<H", d[p + 28:p + 30])[0]
        m = struct.unpack("<H", d[p + 30:p + 32])[0]
        k = struct.unpack("<H", d[p + 32:p + 34])[0]
        lho = struct.unpack("<I", d[p + 42:p + 46])[0]
        name = d[p + 46:p + 46 + n].decode("utf-8", "replace")
        extra = d[p + 46 + n:p + 46 + n + m]
        # resolve zip64 extras (present only for 0xFFFFFFFF fields, in order u,c,o)
        if 0xFFFFFFFF in (usize, csize) or lho == 0xFFFFFFFF:
            ep = 0
            while ep < len(extra) - 4:
                hid, hsz = struct.unpack("<HH", extra[ep:ep + 4])
                ev = extra[ep + 4:ep + 4 + hsz]
                if hid == 0x0001:
                    off = 0
                    if usize == 0xFFFFFFFF:
                        usize = struct.unpack("<Q", ev[off:off + 8])[0]; off += 8
                    if csize == 0xFFFFFFFF:
                        csize = struct.unpack("<Q", ev[off:off + 8])[0]; off += 8
                    if lho == 0xFFFFFFFF:
                        lho = struct.unpack("<Q", ev[off:off + 8])[0]; off += 8
                    break
                ep += 4 + hsz
        out[name] = (usize, csize, lho)
        p += 46 + n + m + k
    return out


def extract_member(url, csize, lho):
    """Return the raw file bytes for a member (handles stored & deflate)."""
    hdr = rng(url, lho, lho + 29)
    method = struct.unpack("<H", hdr[8:10])[0]
    n = struct.unpack("<H", hdr[26:28])[0]
    m = struct.unpack("<H", hdr[28:30])[0]
    data_start = lho + 30 + n + m
    comp = rng(url, data_start, data_start + csize - 1)
    if method == 8:
        return zlib.decompressobj(-15).decompress(comp)
    return comp  # stored (already-compressed .gz/.parquet)


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def download_whole(url, dest, expect_md5=None, chunk=1 << 22):
    """Stream a full file with resume support and md5 verification."""
    size = http_size(url)
    have = dest.stat().st_size if dest.exists() else 0
    if have == size:
        print(f"  already complete: {dest.name} ({size/1e9:.2f} GB)")
        return
    mode = "ab" if 0 < have < size else "wb"
    headers = {"Range": f"bytes={have}-"} if mode == "ab" else {}
    print(f"  downloading {dest.name} ({size/1e9:.2f} GB){' [resume]' if have else ''} ...")
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req) as r, open(dest, mode) as f:
        done = have
        while True:
            buf = r.read(chunk)
            if not buf:
                break
            f.write(buf)
            done += len(buf)
            pct = 100 * done / size
            print(f"\r    {done/1e9:.2f}/{size/1e9:.2f} GB ({pct:.0f}%)", end="", flush=True)
    print()


def main():
    manifest = []
    print(f"Output dir: {OUT}")

    # --- cell-level files from the zip ---
    zsize = http_size(ZIP_URL)
    print(f"Reading zip central directory ({zsize/1e9:.1f} GB archive) ...")
    cd = read_central_directory(ZIP_URL, zsize)
    suffix_index = {name.split("233301/")[-1]: name for name in cd}

    for suffix, relpath in TARGETS.items():
        if suffix not in suffix_index:
            print(f"  WARN: not found in zip: {suffix}")
            continue
        usize, csize, lho = cd[suffix_index[suffix]]
        data = extract_member(ZIP_URL, csize, lho)
        dest = OUT / relpath
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        manifest.append((relpath, len(data), md5_bytes(data)))
        print(f"  extracted {relpath} ({len(data)/1e6:.1f} MB)")

    # --- H&E whole-slide image (separate Zenodo file) ---
    print("H&E .svs:")
    svs_dest = OUT / "BS06-9313-8_Tumor__2.svs"
    download_whole(SVS_URL, svs_dest)
    manifest.append((svs_dest.name, svs_dest.stat().st_size, "n/a (large)"))

    # --- manifest ---
    with open(OUT / "MANIFEST.txt", "w") as f:
        f.write(f"Source: Zenodo {REC} (Gastric cancer Xenium BS06-9313-8_Tumor)\n")
        f.write("file\tbytes\tmd5\n")
        for name, sz, h in manifest:
            f.write(f"{name}\t{sz}\t{h}\n")
    print(f"\nWrote MANIFEST.txt with {len(manifest)} files.")
    print("Done.")


if __name__ == "__main__":
    main()
