"""Relative photometric scale per exposure and CCD from repeated static field sources.

PSF photometry of field stars (ePSF, smooth over the focal plane, constant in time) in microJy with the header FLXSCALE. Each star's mean over its
exposures is removed, then a per-exposure term and a per-CCD term are fitted robustly (CCD term common to all exposures).
Output: WORK/zeropoints.json, WORK/psf/starphot.npz, results/zeropoint_summary.json
"""
import argparse
import json
from pathlib import Path

import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    z = np.load(a.work / "psf" / "stars.npz")
    M = z["M"]
    h = np.load(a.work / "psf" / "starphot.npz")
    P = np.column_stack([h["f"], h["ferr"], h["x"], h["y"], h["chi"]])
    scale = {}
    for p in (a.work / "headers").glob("*.json"):
        r = json.loads(p.read_text())
        scale[(int(r["visit"]), r["dither"])] = [q["FLXSCALE"] for q in r["quads"]]
    fs = np.array([scale[(int(m[1]), int(m[2]))][int(m[0]) - 1] for m in M])
    f, ef = P[:, 0] * fs, P[:, 1] * fs
    ap10 = M[:, 7] * fs
    ok = np.isfinite(f) & (f > 0) & (ef > 0) & (P[:, 4] < 4)
    # star identity: sky grouping at 0.4"
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    xy = np.column_stack([M[:, 9] * np.cos(np.radians(4.2)), M[:, 10]]) * 3600
    pr = cKDTree(xy).query_pairs(0.4, output_type="ndarray")
    _, sid = connected_components(coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(xy),) * 2), directed=False)
    ek = [f"{int(m[1])}_{int(m[2])}" for m in M]
    U, ei = np.unique(ek, return_inverse=True)
    ci = ((M[:, 0] - 1) // 4).astype(int)
    q = -np.log(np.where(ok, f, 1))                       # log-flux deficits; term > 0 means the exposure reads faint
    s2 = np.where(ok, (ef / np.where(ok, f, 1))**2 + 0.007**2, 1)
    E, Cc, mu = np.zeros(len(U)), np.zeros(36), np.zeros(sid.max() + 1)
    nst = np.bincount(sid[ok], minlength=len(mu))
    use = ok & (nst[sid] >= 2)
    w = np.where(use, 1 / s2, 0)
    for it in range(30):
        r = q - E[ei] - Cc[ci]
        mu = np.bincount(sid, w * r, len(mu)) / np.maximum(np.bincount(sid, w, len(mu)), 1e-9)
        r = q - mu[sid] - Cc[ci]
        E = np.bincount(ei, w * r, len(U)) / (np.bincount(ei, w, len(U)) + 1 / 0.02**2)
        r = q - mu[sid] - E[ei]
        Cc = np.bincount(ci, w * r, 36) / (np.bincount(ci, w, 36) + 1 / 0.03**2)
        Cc -= Cc.mean()
        r = q - mu[sid] - E[ei] - Cc[ci]
        w = np.where(use & (np.abs(r) < 4 * np.sqrt(s2)), 1 / s2, 0)
    r0 = q - (np.bincount(sid, w * q, len(mu)) / np.maximum(np.bincount(sid, w, len(mu)), 1e-9))[sid]
    g = (w > 0) & (nst[sid] >= 3)
    corr = np.sqrt(nst[sid] / np.maximum(nst[sid] - 1, 1))
    mad = lambda v: float(1.4826 * np.median(np.abs(v - np.median(v))))
    mag = 23.9 - 2.5 * np.log10(np.where(ok, f, 1))
    bins = []
    for lo in np.arange(18.5, 23.5, 0.5):
        k = g & (mag >= lo) & (mag < lo + 0.5)
        if k.sum() > 30:
            bins.append([float(lo), int(k.sum()), mad((r0 * corr)[k]), mad((r * corr)[k]), float(np.median((ef / f)[k]))])
    fac = {f"{u.split('_')[0]}_{u.split('_')[1]}_{c}": float(np.exp(E[i] + Cc[c])) for i, u in enumerate(U) for c in range(36)}
    json.dump(dict(factor=fac), open(a.work / "zeropoints.json", "w"))
    js = dict(star_images=int(len(M)), used=int((w > 0).sum()), stars=int((nst >= 2).sum()), exposures=len(U), exposure_term_rms=float(E.std()), exposure_term_range=[float(E.min()), float(E.max())],
              ccd_term_rms=float(Cc.std()), ccd_terms=[round(float(v), 4) for v in Cc], stars_per_exposure_median=float(np.median(np.bincount(ei[w > 0], minlength=len(U)))),
              columns="mag_lo, n, scatter before, scatter after, median formal error", repeatability=bins, psf_to_ap10=float(np.median((f / ap10)[ok])))
    json.dump(js, open(a.out / "zeropoint_summary.json", "w"), indent=1)
    print(json.dumps(js, indent=0)[:2500])


if __name__ == "__main__":
    main()
