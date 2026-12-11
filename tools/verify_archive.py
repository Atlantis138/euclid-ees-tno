#!/usr/bin/env python3
"""Check that archive/euclid-ees is byte-identical to the migration snapshot.

Usage:
    python3 tools/verify_archive.py            # verify against archive/SHA256SUMS
    python3 tools/verify_archive.py --write    # regenerate (only after an approved re-import)
"""
import argparse
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TREE = ROOT / "archive" / "euclid-ees"
SUMS = ROOT / "archive" / "SHA256SUMS"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def current():
    return {p.relative_to(ROOT).as_posix(): digest(p)
            for p in sorted(TREE.rglob("*")) if p.is_file() and "__pycache__" not in p.parts}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    now = current()
    if args.write:
        SUMS.write_text("".join(f"{h}  {p}\n" for p, h in now.items()))
        print(f"wrote {len(now)} entries to {SUMS.relative_to(ROOT)}")
        return 0
    expected = dict(reversed(line.split("  ", 1)) for line in SUMS.read_text().splitlines())
    expected = {p: h for p, h in expected.items()}
    missing = sorted(set(expected) - set(now))
    extra = sorted(set(now) - set(expected))
    changed = sorted(p for p in set(now) & set(expected) if now[p] != expected[p])
    for label, items in (("MISSING", missing), ("EXTRA", extra), ("CHANGED", changed)):
        for p in items:
            print(f"{label}: {p}")
    if missing or extra or changed:
        print("archive verification FAILED", file=sys.stderr)
        return 1
    print(f"archive OK: {len(now)} files match {SUMS.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
