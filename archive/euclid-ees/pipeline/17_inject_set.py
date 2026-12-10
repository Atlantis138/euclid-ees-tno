"""Phase 1, P4: image-injection depth test on 8 observations spread through the survey (PHASE1_PLAN.md 5.1).

The 8 observations are positions 10, 28, 46, 64, 82, 100, 118, 136 of the time-sorted list of all 149
(66306, done in phase 0, is at position 105, so no position hits it). For each one whose catalogue and
astrometry are finished, the stack is downloaded again, 10_inject.py is run (same code as phase 0), and
the images are deleted. Resumable (skips observations whose data/inject_OBS.json exists).

usage: python3 euclid-ees/pipeline/17_inject_set.py [--loop]
"""
import os
import shutil
import subprocess
import sys
import time

from common import DATA, WORK, load, log

HERE = os.path.dirname(os.path.abspath(__file__))
DL = __import__("importlib").import_module("03_download")
SV = __import__("importlib").import_module("14_survey")
POSITIONS = (10, 28, 46, 64, 82, 100, 118, 136)


def chosen(inv):
    order = [o["id"] for o in sorted(inv, key=lambda o: o["tmid_mjd"])]
    return [order[p - 1] for p in POSITIONS]


def main(argv):
    inv = load("inventory.json")["obs"]
    byid = {o["id"]: o for o in inv}
    sel = chosen(inv)
    log("injection set:", sel)
    while True:
        todo = [o for o in sel if not os.path.exists(os.path.join(DATA, f"inject_{o}.json"))]
        if not todo:
            log("injection set finished")
            return 0
        ready = [o for o in todo if SV.has_astrometry(o)]
        for oid in ready:
            if SV.free_gb() < 25:
                log("injection: waiting for disk", round(SV.free_gb(), 1))
                break
            t0 = time.time()
            d = DL.obs_dir(oid)
            try:
                # the extraction deleted the images but left the download markers: clear them and fetch again
                if not (os.path.exists(os.path.join(d, "STK.fits")) and os.path.exists(os.path.join(d, "WGT.fits"))):
                    for k in os.listdir(d):
                        if k.endswith(".done") or k in ("downloaded", "extracted"):
                            os.remove(os.path.join(d, k))
                    DL.download_obs(byid[oid])
                r = subprocess.run([sys.executable, os.path.join(HERE, "10_inject.py"), oid],
                                   capture_output=True, text=True)
                if r.returncode != 0:
                    log("injection FAILED", oid, r.stderr[-1500:])
                    return 1
                log(f"injection done {oid} in {time.time() - t0:.0f} s")
            finally:
                for k in ("STK.fits", "WGT.fits"):          # keep the directory and PSF, as the survey does
                    if os.path.exists(os.path.join(d, k)):
                        os.remove(os.path.join(d, k))
                for k in os.listdir(os.path.join(WORK, "stk")):
                    if k.startswith(f"fake_{oid}") or k.startswith(f"inj_{oid}"):
                        shutil.rmtree(os.path.join(WORK, "stk", k), ignore_errors=True)
        if "--loop" not in argv:
            return 0
        time.sleep(300)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
