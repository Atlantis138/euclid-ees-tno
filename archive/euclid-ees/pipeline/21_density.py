"""Phase 1, P7: efficiency-corrected surface density of slow movers (PHASE1_PLAN.md section 7).

* Objects: identified known TNOs plus unidentified tracks that survived vetting ("kept"), with mean VIS
  magnitude m and rate v.
* Efficiency eps(m, v) from the per-tile fakes: fraction of all injected fakes (placed where >= 3 stacks
  cover, detection probability from the injection test) that were linked, in bins of m and log v.
* N(<m) = sum over objects with mag < m of 1/eps(m_i, v_i), divided by the area covered by >= 3 stacks;
  error from Poisson statistics of the weighted counts, sqrt(sum 1/eps^2).
* Also split by ecliptic latitude into two bands at the area-median |beta| (the strip covers |beta| < 1.1 deg;
  area per band from the inventory coverage grid, >= 3 observations).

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
    # area with >= 3 observations, total and per ecliptic-latitude band
    z = np.load(os.path.join(WORK, "coverage.npz"))
    has_stack = {o["id"] for o in load("inventory.json")["obs"] if o["stk"] and o["wgt"]}     # D9
    keep = np.array([str(k) in has_stack for k in z["ids"]])
    depth = z["masks"][keep].sum(0)
    GX, GY = np.meshgrid(z["gx"], z["gy"])
    sel = depth >= 3
    ra, de = untan(GX.ravel()[sel], GY.ravel()[sel])
    beta = ecl_lat(ra, de)
    cell = INV.CELL ** 2
    area_tot = float(sel.sum() * cell)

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
    log("area >=3 obs", round(area_tot, 2), "deg2;", len(objs), "objects;",
        [(r["m"], r["n_raw"], r["per_deg2"]) for r in res["all"]])
    save("density.json", dict(note="N(<m) per deg2 of TNO-like slow movers (<= 1\"/h), efficiency-corrected with "
                                   "the per-tile fakes; VIS AB.",
                              mag_bins=MBINS.tolist(), rate_bins=VBINS.tolist(),
                              efficiency=np.where(np.isfinite(E), np.round(E, 3), None).tolist(), n_fakes=N.tolist(),
                              objects=objs, density=res))


if __name__ == "__main__":
    sys.exit(main())
