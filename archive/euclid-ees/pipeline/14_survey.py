"""Phase 1, P2: process every EES observation in time order -- download (prefetching the next one),
extract (04_extract.py, deletes the images), Gaia astrometry per footprint (06_astrometry.py --per-obs).

Resumable: an observation whose catalogue already has ra_c is skipped; a failure is logged and the
driver moves on (rerun to retry). Writes work/survey.log and data/survey_status.json.

usage: python3 euclid-ees/pipeline/14_survey.py [--limit N]
"""
import json
import os
import shutil
import subprocess
import sys
import threading
import time
import zipfile

from common import DATA, WORK, load, log, save

HERE = os.path.dirname(os.path.abspath(__file__))
DL = __import__("importlib").import_module("03_download")
MIN_FREE_GB = 15


def has_astrometry(oid):
    p = os.path.join(WORK, "cat", oid + ".npz")
    if not os.path.exists(p):
        return False
    try:
        with zipfile.ZipFile(p) as z:
            return "ra_c.npy" in z.namelist()
    except zipfile.BadZipFile:
        return False


def free_gb():
    return shutil.disk_usage(WORK).free / 1e9


def run(args):
    t0 = time.time()
    r = subprocess.run([sys.executable] + args, capture_output=True, text=True)
    if r.returncode != 0:
        log("FAILED", " ".join(args[-2:]), r.stderr[-1500:])
    return r.returncode, time.time() - t0


def main(argv):
    limit = int(argv[argv.index("--limit") + 1]) if "--limit" in argv else None
    inv = load("inventory.json")["obs"]
    order = [o["id"] for o in sorted(inv, key=lambda o: o["tmid_mjd"])]
    byid = {o["id"]: o for o in inv}
    todo = [k for k in order if not has_astrometry(k)]
    if limit:
        todo = todo[:limit]
    log(f"survey: {len(order)} observations, {len(todo)} to do")
    status_p = os.path.join(DATA, "survey_status.json")
    status = load("survey_status.json") if os.path.exists(status_p) else dict(done={}, failed={})
    prefetch = {}

    def fetch(oid):
        try:
            d = DL.obs_dir(oid)
            if not os.path.exists(os.path.join(d, "downloaded")):
                DL.download_obs(byid[oid])
        except Exception as e:  # noqa: BLE001
            log("download failed", oid, e)

    for n, oid in enumerate(todo):
        if free_gb() < MIN_FREE_GB:
            log("STOP: low disk", round(free_gb(), 1), "GB")
            break
        th = prefetch.pop(oid, None)
        if th is None:
            th = threading.Thread(target=fetch, args=(oid,))
            th.start()
        th.join()
        if n + 1 < len(todo):
            nxt = todo[n + 1]
            prefetch[nxt] = threading.Thread(target=fetch, args=(nxt,))
            prefetch[nxt].start()
        d = os.path.join(WORK, "stk", oid)
        if not os.path.exists(os.path.join(d, "downloaded")):
            status["failed"][oid] = "download"
            save("survey_status.json", status)
            continue
        rc, te = run([os.path.join(HERE, "04_extract.py"), oid])
        if rc != 0:
            status["failed"][oid] = "extract"
            save("survey_status.json", status)
            continue
        rc, ta = run([os.path.join(HERE, "06_astrometry.py"), oid, "--per-obs"])
        if rc != 0:
            status["failed"][oid] = "astrometry"
            save("survey_status.json", status)
            continue
        status["failed"].pop(oid, None)
        status["done"][oid] = dict(extract_s=round(te), astrometry_s=round(ta), t=time.strftime("%H:%M:%S"))
        save("survey_status.json", status)
        log(f"done {oid} ({n + 1}/{len(todo)}) extract {te:.0f} s, astrometry {ta:.0f} s, "
            f"free {free_gb():.0f} GB")
    log("survey driver finished;", len(status["done"]), "done,", len(status["failed"]), "failed")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
