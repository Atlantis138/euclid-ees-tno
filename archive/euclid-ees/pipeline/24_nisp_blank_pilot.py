"""D14 pilot (exploratory, not pre-registered; run after reading EXT_REPORT D2): phase-1 NISP pipeline on blank tracks.
80 random kept tracks, each shifted by 6-60" in 2 random directions; measured with 11_nisp.measure
and combined with 11_nisp.combine + 23_page1.nisp_track, exactly as the phase-1 numbers."""
import concurrent.futures as cf
import importlib
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import WORK, load, log  # noqa: E402

nis = importlib.import_module("11_nisp")
PG = importlib.import_module("23_page1")

T, inv = nis.targets(True)
nisp = load("nisp_phase1.json")
AC = {b: (v["apcor"],) for b, v in nisp["band_checks"].items()}
labels = sorted({l for l, _, _ in T if l.startswith("P1-")})
rng = np.random.default_rng(20261211)
pick = set(rng.choice(labels, 80, replace=False).tolist())
offs = {}
for l in sorted(pick):
    offs[l] = []
    for k in range(2):
        r, a = rng.uniform(6, 60), rng.uniform(0, 2 * np.pi)
        offs[l].append((float(r * np.sin(a)), float(r * np.cos(a))))

jobs = []
for label, oid, pos in T:
    if label not in pick:
        continue
    for k, (dx, dy) in enumerate(offs[label]):
        def p2(jd, pos=pos, dx=dx, dy=dy):
            p = pos(jd)
            if p is None:
                return None
            return p[0] + dx / 3600 / np.cos(np.radians(p[1])), p[1] + dy / 3600
        jobs.append((f"{label}#{k}", oid, p2))
log(len(jobs), "blank target-observations")


def one(j):
    lab, oid, pos = j
    return lab, oid, nis.measure(lab, oid, pos, inv[oid], AC)


out = {}
with cf.ThreadPoolExecutor(24) as ex:
    for n, (lab, oid, r) in enumerate(ex.map(one, jobs)):
        out.setdefault(lab, {})[oid] = r
        if n % 50 == 0:
            log(n, len(jobs))

blank = {lab: PG.nisp_track({"targets": out}, lab) for lab in out}
real = {l: PG.nisp_track(nisp, l) for l in pick}


def best(r):
    return max([v["snr"] for v in r.values()] or [np.nan])


bb = np.array([best(r) for r in blank.values()])
rb = np.array([best(r) for r in real.values()])
allsnr = np.array([v["snr"] for r in blank.values() for v in r.values()])
res = dict(n_blank=len(bb), blank_any_ge5=int(np.sum(bb >= 5)), blank_frac=float(np.mean(bb >= 5)),
           n_real=len(rb), real_any_ge5=int(np.sum(rb >= 5)),
           blank_band_snr_pct={q: float(np.percentile(allsnr, q)) for q in (5, 16, 50, 84, 95, 99)},
           blank_band_snr_robust_sd=float(1.4826 * np.median(np.abs(allsnr - np.median(allsnr)))),
           blank=blank, real=real, offsets=offs, raw=out)
json.dump(res, open(os.path.join(WORK, "nisp_blank_pilot.json"), "w"), default=float)
log("blank any-band S/N>=5:", res["blank_any_ge5"], "/", res["n_blank"], " real:", res["real_any_ge5"], "/", res["n_real"])
log("blank per-band S/N percentiles", res["blank_band_snr_pct"], "robust sd", res["blank_band_snr_robust_sd"])
