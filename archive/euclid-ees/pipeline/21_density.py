"""Phase 1, P7: efficiency-corrected surface density of slow movers (PHASE1_PLAN.md section 7).

* Objects: identified known TNOs plus unidentified tracks that survived vetting ("kept"), with mean VIS
  magnitude m and rate v.
* Efficiency eps(m, v) from the per-tile fakes: fraction of all injected fakes (placed where >= 3 stacks
  cover, detection probability from the injection test) that were linked, in bins of m and log v.
* N(<m) = sum over objects with mag < m of 1/eps(m_i, v_i), divided by the area searched (covered by >= 3
  full-depth stacks, the search's own coverage test, where the fakes were placed);
  error from Poisson statistics of the weighted counts, sqrt(sum 1/eps^2).
* Also split by ecliptic latitude into two bands at the area-median |beta| (the strip covers |beta| < 1.1 deg).

usage: python3 euclid-ees/pipeline/21_density.py
Output: data/density.json
"""
import glob
import importlib
import json
import os
import sys

import numpy as np

from common import DATA, WORK, load, log, save

INV = importlib.import_module("01_inventory")
MBINS = np.arange(22.0, 27.01, 0.5)
VBINS = np.array([0.02, 0.05, 0.1, 0.2, 0.5, 1.0])


def untan(x, y):
    x, y = np.radians(x), np.radians(y)
    a0, d0 = np.radians(INV.RA_C), np.radians(INV.DEC_C)
    rho = np.hypot(x, y)
    c = np.arctan(rho)
    with np.errstate(invalid="ignore", divide="ignore"):
        dec = np.arcsin(np.cos(c) * np.sin(d0) + np.where(rho > 0, y * np.sin(c) * np.cos(d0) / rho, 0))
    ra = a0 + np.arctan2(x * np.sin(c), rho * np.cos(d0) * np.cos(c) - y * np.sin(d0) * np.sin(c))
    return np.degrees(ra) % 360, np.degrees(dec)


def ecl_lat(ra, dec):
    from astropy.coordinates import SkyCoord, GeocentricTrueEcliptic
    from astropy.time import Time
    import astropy.units as u
    c = SkyCoord(ra=np.atleast_1d(ra) * u.deg, dec=np.atleast_1d(dec) * u.deg)
    return c.transform_to(GeocentricTrueEcliptic(equinox=Time("J2024.0"))).lat.deg


def efficiency(fakes):
    m = np.array([f["mag"] for f in fakes])
    v = np.array([f["rate"] for f in fakes])
    ok = np.array([bool(f["found_tier"]) for f in fakes])
    E = np.full((len(MBINS) - 1, len(VBINS) - 1), np.nan)
    N = np.zeros_like(E, dtype=int)
    for i in range(len(MBINS) - 1):
        for j in range(len(VBINS) - 1):
            s = (m >= MBINS[i]) & (m < MBINS[i + 1]) & (v >= VBINS[j]) & (v < VBINS[j + 1])
            N[i, j] = s.sum()
            if s.sum() >= 5:
                E[i, j] = ok[s].mean()
    return E, N


def eps_of(E, m, v):
    i = int(np.clip(np.searchsorted(MBINS, m) - 1, 0, len(MBINS) - 2))
    j = int(np.clip(np.searchsorted(VBINS, v) - 1, 0, len(VBINS) - 2))
    return E[i, j]


def searched_grid(step=20.0):
    """Points of a step" grid in each tile's core RA range covered by >= 3 full-depth stacks (D9: only
    observations with stacks). Returns ra, dec of the points and the cell area in deg2."""
    from matplotlib.path import Path
    M = importlib.import_module("08_motion")
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    st = step / 3600
    ras, des = [], []
    for p in sorted(glob.glob(os.path.join(DATA, "tiles", "tile_*.json"))):
        T = json.load(open(p))
        if T.get("skipped"):
            continue
        S = [dict(paths=[Path(np.array(f["poly"])) for f in inv[o]["vis"]], nfr=len(inv[o]["vis"]))
             for o in T["obs"] if inv[o]["stk"] and inv[o]["wgt"]]
        if not S:
            continue
        de_all = np.concatenate([np.array(q.vertices)[:, 1] for s in S for q in s["paths"]])
        dmid = np.radians(de_all.mean())
        g = np.mgrid[de_all.min():de_all.max():st, T["ra_a"]:T["ra_b"]:st / np.cos(dmid)]
        pts = np.column_stack([g[1].ravel(), g[0].ravel()])
        n = np.zeros(len(pts), int)
        for s in S:
            n += M.covered(s, pts[:, 0], pts[:, 1])
        ras.append(pts[n >= 3, 0])
        des.append(pts[n >= 3, 1])
    return np.concatenate(ras), np.concatenate(des), st * st


def main():
    P = load("phase1_tracks.json")
    vet = {r["name"]: r["verdict"] for r in load("phase1_vet.json")["tracks"]}
    fk = []
    for p in sorted(glob.glob(os.path.join(DATA, "tiles", "tile_*.json"))):
        fk += json.load(open(p)).get("fakes", [])
    E, N = efficiency(fk)
    objs = []
    for t in P["tracks"]:
        if not (t.get("ident") or vet.get(t["name"]) == "kept"):
            continue
        m = float(np.mean(t["mags"]))
        d0 = min(t["dets"], key=lambda d: d["jd"])
        e = eps_of(E, m, t["rate"])
        objs.append(dict(name=t["name"], ident=(t.get("ident") or {}).get("name"), mag=round(m, 2), rate=t["rate"],
                         beta=round(float(ecl_lat(d0["ra"], d0["dec"])[0]), 2),
                         eps=None if not np.isfinite(e) else round(float(e), 3)))
    # area searched: covered by >= 3 stacks at full depth, with the search's own test (08_motion.covered, as in
    # 15_tiles.core_area, where the fakes were also placed), tile by tile over each tile's core RA range; the
    # inventory coverage grid counts any frame overlap and gives a larger, inconsistent area (17.25 deg2)
    ra, de, cell = searched_grid()
    beta = ecl_lat(ra, de)
    area_tot = float(len(ra) * cell)

    def nlt(group, area):
        out = []
        for mlim in MBINS[1:]:
            w = [1 / o["eps"] for o in group if o["mag"] < mlim and o["eps"]]
            n_raw = sum(1 for o in group if o["mag"] < mlim)
            out.append(dict(m=round(float(mlim), 2), n_raw=n_raw, n_corr=round(float(np.sum(w)), 2),
                            per_deg2=round(float(np.sum(w)) / area, 3) if area > 0 else None,
                            err=round(float(np.sqrt(np.sum(np.square(w)))) / area, 3) if area > 0 else None))
        return out
    res = dict(area_deg2_ge3=round(area_tot, 3), all=nlt(objs, area_tot), by_beta=[])
    # the strip spans only |beta| <~ 1.1 deg: two bands split at the area-median |beta| (fixed by geometry,
    # not by the detections)
    bmed = float(np.median(np.abs(beta)))
    res["beta_split_deg"] = round(bmed, 3)
    for lo, hi in ((0.0, bmed), (bmed, 90.0)):
        a = float(((np.abs(beta) >= lo) & (np.abs(beta) < hi)).sum() * cell)
        g = [o for o in objs if lo <= abs(o["beta"]) < hi]
        res["by_beta"].append(dict(beta=[lo, hi], area_deg2=round(a, 3), n=len(g), cum=nlt(g, a)))
    # vetting losses (the fakes are not vetted): rule 2 (bright star within 20") removes real objects at the rate
    # bright stars cover the sky; measured on tier-1 tracks not removed by rule 1 (same rate on the known TNOs)
    V = load("phase1_vet.json")["tracks"]
    t1 = [r for r in V if r["tier"] == 1 and "1" not in r.get("reasons", []) and r["verdict"] != "identified"]
    n2 = sum(1 for r in t1 if "2" in r.get("reasons", []))
    res["vetting_completeness"] = dict(value=round(1 - n2 / len(t1), 4), rule2_rejected=n2, tier1_tracks=len(t1),
                                       note="divide per_deg2 by this to include the area lost around bright stars")
    log("area >=3 obs", round(area_tot, 2), "deg2;", len(objs), "objects;",
        [(r["m"], r["n_raw"], r["per_deg2"]) for r in res["all"]])
    save("density.json", dict(note="N(<m) per deg2 of TNO-like slow movers (<= 1\"/h), efficiency-corrected with "
                                   "the per-tile fakes; VIS AB.",
                              mag_bins=MBINS.tolist(), rate_bins=VBINS.tolist(),
                              efficiency=np.where(np.isfinite(E), np.round(E, 3), None).tolist(), n_fakes=N.tolist(),
                              objects=objs, density=res))


if __name__ == "__main__":
    sys.exit(main())
