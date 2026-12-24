"""Relative registration of the exposures of each target from static field sources, plus WCS repeatability.

For every target: sources matched in sky coordinates across its exposures; per-exposure offsets (arcsec, to be ADDED to the
header sky position) minimise the scatter about the mean source positions, with zero weighted mean.
Output: WORK/shifts.json, results/registration_summary.json
"""
import argparse
import json
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def one(p):
    z = np.load(p, allow_pickle=False)
    t, C, keys = z["tab"], {k: i for i, k in enumerate(z["cols"])}, [str(k) for k in z["keys"]]
    sn = t[:, C["f1"]] / t[:, C["e1"]]
    g = (sn > 12) & (t[:, C["nbad3"]] == 0) & (t[:, C["fr50"]] < 3.2) & (t[:, C["sat"]] < 9000)
    t, sn = t[g], sn[g]
    if len(t) < 10:
        return p.stem, {}, None
    cd = np.cos(np.radians(np.median(t[:, C["dec"]])))
    ra0, de0 = np.median(t[:, C["ra"]]), np.median(t[:, C["dec"]])
    xy = np.column_stack([(t[:, C["ra"]] - ra0) * cd, t[:, C["dec"]] - de0]) * 3600
    e = t[:, 0].astype(int)
    sh = np.zeros((len(keys), 2))
    sig = np.hypot(np.maximum(t[:, C["fr50"]], 1.1) * 100 * 0.85 / sn, 6.0) / 1000        # arcsec, compact sources
    for it in range(6):
        q = xy + sh[e]
        tree = cKDTree(q)
        rad = 0.25 if it == 0 else 0.12
        pr = tree.query_pairs(rad, output_type="ndarray")
        pr = pr[e[pr[:, 0]] != e[pr[:, 1]]]
        if len(pr) < 5:
            break
        # least squares of pair differences d = s_i - s_j with robust weights
        d = q[pr[:, 1]] - q[pr[:, 0]]
        w = 1 / (sig[pr[:, 0]]**2 + sig[pr[:, 1]]**2)
        w = w / (1 + (d**2).sum(1) * w / 8)
        n = len(keys)
        N = np.zeros((n, n))
        r = np.zeros((n, 2))
        a, b = e[pr[:, 0]], e[pr[:, 1]]
        np.add.at(N, (a, a), w), np.add.at(N, (b, b), w), np.add.at(N, (a, b), -w), np.add.at(N, (b, a), -w)
        np.add.at(r, a, w[:, None] * d), np.add.at(r, b, -w[:, None] * d)
        N += np.eye(n) * 1e-3 * max(np.trace(N) / n, 1e-9)
        ds = np.linalg.solve(N, r)
        ds -= ds[np.unique(e)].mean(0)
        sh += ds
    es = np.bincount(e, minlength=len(keys))
    chi = float(np.median((d**2).sum(1) * 1 / (sig[pr[:, 0]]**2 + sig[pr[:, 1]]**2)) / 1.386)
    return p.stem, {k: [round(float(v), 5) for v in sh[i]] + [int(es[i])] for i, k in enumerate(keys)}, (len(pr), chi)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    with Pool(4) as pool:
        L = pool.map(one, sorted(p for p in (a.work / "sources").glob("P1-*.npz") if ".part" not in p.name), chunksize=4)
    S = {n: s for n, s, _ in L}
    json.dump(S, open(a.work / "shifts.json", "w"))
    v = np.array([x[:2] for s in S.values() for x in s.values() if x[2] >= 5]) * 1000
    m = np.array([q for *_, q in L if q])
    js = dict(targets=len(L), exposures=len(v), shift_rms_mas=[float(np.std(v[:, 0])), float(np.std(v[:, 1]))], shift_p99_mas=float(np.percentile(np.hypot(v[:, 0], v[:, 1]), 99)),
              median_pairs=float(np.median(m[:, 0])), pair_chi2_scale=float(np.median(m[:, 1])), no_solution=[n for n, s, q in L if q is None])
    json.dump(js, open(a.out / "registration_summary.json", "w"), indent=1)
    print(js)


if __name__ == "__main__":
    main()
