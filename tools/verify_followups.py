"""Run the archived P1-589 and P1-599 evidence checks without fetching images."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
STUDIES = ROOT / "studies"
CHECKS = {
    "2026-12-22-p1589": ("code/verify.py",),
    "2026-12-22-p1589-audit": ("code/evidence.py", "verify"),
    "2026-12-22-p1599": ("code/checks.py",),
    "2026-12-22-p1599-extension": ("code/verify.py",),
}


def verify_index():
    """The pinned index belongs to a different line of history from work."""
    for name in ("2026-12-22-p1589", "2026-12-22-p1599"):
        folder = STUDIES / name
        ref = json.loads((folder / "config/search.json").read_text())["index"]
        manifest = json.loads((folder / "results/MANIFEST.json").read_text())
        data = subprocess.check_output(["git", "show", ref], cwd=ROOT)
        if (
            ref != manifest["index"]
            or hashlib.sha256(data).hexdigest() != manifest["index_sha256"]
        ):
            raise ValueError(f"{name} index differs from the registered input")
    print("Pinned HSC index matches both manifests.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--index",
        action="store_true",
        help="also verify the pinned HSC index from local Git history",
    )
    args = parser.parse_args()
    if args.index:
        verify_index()
    with TemporaryDirectory(prefix="ees-evidence-") as scratch:
        env = dict(
            os.environ, WORK=scratch, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"
        )
        # The original checks use assertions and create scratch folders on import.
        env.pop("PYTHONOPTIMIZE", None)
        for name, command in CHECKS.items():
            print(f"Checking {name}", flush=True)
            subprocess.run(
                [sys.executable, "-B", *command],
                cwd=STUDIES / name,
                env=env,
                check=True,
            )
    print(f"All {len(CHECKS)} evidence checks passed.")


if __name__ == "__main__":
    main()
