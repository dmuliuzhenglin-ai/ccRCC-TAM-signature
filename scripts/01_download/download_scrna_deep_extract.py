# -*- coding: utf-8 -*-
"""
download_scrna_deep_extract.py
------------------------------
Recursively unpack nested archives inside an extracted cohort folder.

GEO supplementary archives can be nested, e.g. tar.gz -> tar -> zip -> 10x
barcodes/features/matrix. This walks the extracted tree, detects archive type
from magic bytes (gzip / tar / zip), and unpacks each level into a sibling
``<stem>__<kind>`` folder, recursing until only data files remain.

Usage:
  python download_scrna_deep_extract.py --gse GSE207493
  python download_scrna_deep_extract.py --root D:\\...\\GSE159115\\extracted

Original downloaded archives in the ``suppl`` folder are never modified.
"""

import argparse
import gzip
import io
import os
import re
import shutil
import tarfile
import zipfile
from pathlib import Path

DATA_ROOT = Path(r"D:\KIRC_IJMS\data\raw\scRNA")
DEPTH_LIMIT = 6

# Sample-level data gzip files are read directly by the downstream loader and
# must NOT be gunzipped again during nested archive unpacking.
DATA_GZ_SUFFIXES = (".mtx.gz", ".tsv.gz", ".csv.gz", ".barcodes.tsv.gz", ".txt.gz")


def magic(p: Path) -> bytes:
    with open(p, "rb") as f:
        return f.read(262)


def detect(p: Path) -> str:
    b = magic(p)
    if b[:2] == b"\x1f\x8b":
        return "gzip"
    # Tar: member name at 0, checksum at 257 "ustar" at 257/263.
    if b[257:262] in (b"ustar", b"ustar ") or b[257:263] == b"ustar\x00":
        return "tar"
    if b[:4] == b"PK\x03\x04":
        return "zip"
    return "data"


def unpack_tar(arc: Path, dest: Path) -> list[str]:
    dest.mkdir(parents=True, exist_ok=True)
    mode = "r:gz" if arc.suffix.lower() in (".gz",) and arc.name.lower().endswith(".tar.gz") else "r:"
    with tarfile.open(arc, mode) as tf:
        members = [m.name for m in tf.getmembers() if m.isfile()]
        tf.extractall(dest, filter="data")
    return members


def unpack_zip(arc: Path, dest: Path) -> list[str]:
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(arc) as z:
        members = [n for n in z.namelist() if not n.endswith("/")]
        z.extractall(dest)
    return members


def unpack_gzip(arc: Path, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(arc, "rb") as fi, open(dest, "wb") as fo:
        shutil.copyfileobj(fi, fo, length=1024 * 1024)
    return dest


def deep_extract(root: Path, depth: int = 0) -> None:
    if depth > DEPTH_LIMIT:
        return
    for dp, _, fs in os.walk(root):
        for f in fs:
            p = Path(dp) / f
            if p.is_symlink():
                continue
            if f.lower().endswith(DATA_GZ_SUFFIXES):
                continue
            try:
                kind = detect(p)
            except OSError:
                continue
            if kind == "data":
                continue
            stem = re.sub(r"\.(tar\.gz|tgz|tar|gz|zip)$", "", f, flags=re.I)
            if kind == "gzip":
                out = p.parent / (stem + ".gunzipped")
                if out.exists():
                    continue
                print(f"[depth {depth}] gunzip {p.name} -> {out.name}")
                unpack_gzip(p, out)
                deep_extract(out.parent, depth + 1)
            elif kind == "tar":
                dest = p.parent / (stem + "__tar")
                if dest.exists():
                    continue
                print(f"[depth {depth}] tar {p.name} -> {dest.name}/")
                members = unpack_tar(p, dest)
                print(f"    members: {len(members)}")
                deep_extract(dest, depth + 1)
            elif kind == "zip":
                dest = p.parent / (stem + "__zip")
                if dest.exists():
                    continue
                print(f"[depth {depth}] zip {p.name} -> {dest.name}/")
                members = unpack_zip(p, dest)
                print(f"    entries: {len(members)}")
                deep_extract(dest, depth + 1)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gse", default=None)
    ap.add_argument("--root", default=None)
    args = ap.parse_args()
    if args.root:
        root = Path(args.root)
    elif args.gse:
        root = DATA_ROOT / args.gse / "extracted"
    else:
        raise SystemExit("need --gse or --root")
    print(f"Deep-extracting under {root}")
    deep_extract(root)
    # Final inventory of data files.
    exts = {".h5", ".h5ad", ".mtx", ".mtx.gz", ".csv", ".csv.gz", ".rds", ".gz", ".tsv", ".tsv.gz", ".txt"}
    n = 0
    for dp, _, fs in os.walk(root):
        for f in fs:
            if Path(f).suffix.lower() in exts:
                n += 1
    print(f"Final data files in {root}: {n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
