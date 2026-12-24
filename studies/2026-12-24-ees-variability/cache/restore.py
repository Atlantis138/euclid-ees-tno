"""Unpack the measurement cache into a work directory. Standard library only.

usage: python restore.py --work WORK [--only targets,matched,...] [--verify-only]
"""
import argparse
import hashlib
import io
import json
import sys
import tarfile
from pathlib import Path

here = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--work", type=Path)
ap.add_argument("--only", default="")
ap.add_argument("--verify-only", action="store_true")
a = ap.parse_args()
if not a.verify_only and a.work is None:
    ap.error("--work is required")
M = json.loads((here / "manifest.json").read_text())
want = set(filter(None, a.only.split(","))) or set(M)
if want - set(M):
    sys.exit(f"unknown archive {sorted(want - set(M))}; available: {sorted(M)}")
for n in sorted(want):
    b = b"".join((here / p).read_bytes() for p in M[n]["parts"])
    if hashlib.sha256(b).hexdigest() != M[n]["sha256"]:
        sys.exit(f"{n}: checksum mismatch")
    if not a.verify_only:
        a.work.mkdir(parents=True, exist_ok=True)
        with tarfile.open(fileobj=io.BytesIO(b), mode="r:xz") as t:
            t.extractall(a.work, filter="data")
    print(n, "ok", len(b))
