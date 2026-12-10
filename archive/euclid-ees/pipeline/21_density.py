"""Phase 1, P7: efficiency-corrected surface density of slow movers (PHASE1_PLAN.md section 7).

* Objects: identified known TNOs plus unidentified tracks that survived vetting ("kept"), with mean VIS
  magnitude m and rate v.
* Efficiency eps(m, v) from the per-tile fakes: fraction of all injected fakes (placed where >= 3 stacks
  cover, detection probability from the injection test) that were linked, in bins of m and log v.
* N(<m) = sum over objects with mag < m of 1/eps(m_i, v_i), divided by the area searched (covered by >= 3
  full-depth stacks, the search's own coverage test, where the fakes were placed);
  error from Poisson statistics of the weighted counts, sqrt(sum 1/eps^2).
* Also split by ecliptic latitude into two bands at the area-median |beta| (the strip covers |beta| < 1.1 deg).
* D13: only tracks whose earliest detection lies in the searched area are counted; two completeness factors the
  fakes do not contain are measured and applied in per_deg2_final: vetting (rule 2, bright stars) and wrel
  (the wrel > 0.5 cut, which the fakes skipped).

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


DEV = ("66306", "66309", "66312", "66324", "66332", "66335", "66338", "66341", "66347", "66350")   # phase-0 obs


def searched_grid(step=20.0, dev_flag=False):
    """Points of a step" grid in each tile's core RA range covered by >= 3 full-depth stacks (D9: only
    observations with stacks). Returns ra, dec of the points and the cell area in deg2."""
    from matplotlib.path import Path
    M = importlib.import_module("08_motion")
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    st = step / 3600
    ras, des, devs = [], [], []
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
        dv = np.zeros(len(pts), bool)
        for s, o in zip(S, [o for o in T["obs"] if inv[o]["stk"] and inv[o]["wgt"]]):
            c = M.covered(s, pts[:, 0], pts[:, 1])
            n += c
            if o in DEV:
                dv |= c
        ras.append(pts[n >= 3, 0])
        des.append(pts[n >= 3, 1])
        devs.append(dv[n >= 3])
    if dev_flag:
        return np.concatenate(ras), np.concatenate(des), st * st, np.concatenate(devs)
    return np.concatenate(ras), np.concatenate(des), st * st


def wrel_completeness():
    """D13. The fakes were given wrel = 1, but the search only uses detections with wrel > 0.5, and the frame
    polygons (used to place the fakes and to measure the area) do not see the low-weight regions inside the
    footprint. Re-weight every fake by the chance that it still has >= 3 usable detections once the real local
    wrel is applied: at each stack epoch whose polygons cover the fake, look up wrel of the nearest real
    source (within 10"); n_cov covering stacks, n_good of them with wrel > 0.5; with p = p(m) from the image
    injection test, weight = P(Bin(n_good, p) >= 3) / P(Bin(n_cov, p) >= 3)."""
    from matplotlib.path import Path
    from scipy.spatial import cKDTree
    from scipy.stats import binom
    M = importlib.import_module("08_motion")
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    comp = load("inject_66306.json")["completeness"]
    cm = np.array([c["mag"] for c in comp])
    cf = np.array([c["frac"] for c in comp])
    rows = []
    n_miss = 0
    for p in sorted(glob.glob(os.path.join(DATA, "tiles", "tile_*.json"))):
        T = json.load(open(p))
        if T.get("skipped") or not T.get("fakes"):
            continue
        a, b = T["ra_a"], T["ra_b"]
        S = []
        for st in T["stacks"]:
            c = np.load(os.path.join(WORK, "cat", st["id"] + ".npz"))
            ra = c["ra_c"]
            sel = (ra >= a - 0.05) & (ra < b + 0.05)
            S.append(dict(t=st["jd"], tree=cKDTree(M.unitvec(ra[sel], c["dec_c"][sel])), wrel=c["wrel"][sel],
                          paths=[Path(np.array(f["poly"])) for f in inv[st["id"]]["vis"]], nfr=len(inv[st["id"]]["vis"])))
        tref = np.median([s["t"] for s in S])
        for f in T["fakes"]:
            ex, ey, C, _ = M.accel_dir(f["ra"], f["dec"], tref)
            kk = C / f["dist_au"]
            n_cov = n_good = 0
            for s in S:
                dt = (s["t"] - tref) * 24
                dx = f["rate"] * dt * np.sin(np.radians(f["pa"])) + 0.5 * kk * ex * dt ** 2
                dy = f["rate"] * dt * np.cos(np.radians(f["pa"])) + 0.5 * kk * ey * dt ** 2
                ra = f["ra"] + dx / 3600 / np.cos(np.radians(f["dec"]))
                de = f["dec"] + dy / 3600
                if not M.covered(s, [ra], [de])[0]:
                    continue
                n_cov += 1
                # nearest real source within 10" (a 3" radius is empty ~16% of the time, more often in the
                # shallow low-weight regions themselves, which would bias the estimate)
                d, k = s["tree"].query(M.unitvec([ra], [de])[0], distance_upper_bound=M.chord(10.0))
                n_miss += not np.isfinite(d)
                if not np.isfinite(d) or s["wrel"][k] > 0.5:
                    n_good += 1
            pm = float(np.interp(f["mag"], cm, cf))
            den = binom.sf(2, n_cov, pm)
            w = float(binom.sf(2, n_good, pm) / den) if den > 0 else 1.0
            rows.append((f["mag"], bool(f["found_tier"]), w, n_cov, n_good))
    m = np.array([r[0] for r in rows])
    ok = np.array([r[1] for r in rows])
    w = np.array([r[2] for r in rows])
    frac_slots = float(sum(r[4] for r in rows) / max(1, sum(r[3] for r in rows)))
    by_mag = []
    for lo, hi in zip(MBINS[:-1], MBINS[1:]):
        s = (m >= lo) & (m < hi) & ok
        if s.sum():
            by_mag.append(dict(lo=round(float(lo), 2), hi=round(float(hi), 2), n_found=int(s.sum()),
                               factor=round(float(w[s].mean()), 4)))
    return dict(value=round(float(w[ok].mean()), 4), n_fakes=len(rows), n_found=int(ok.sum()),
                frac_covered_slots_with_wrel_gt_0p5=round(frac_slots, 4), n_lookup_empty=int(n_miss),
                n_found_fakes_losing_track=round(float((1 - w[ok]).sum()), 1), by_mag=by_mag,
                note="multiply eps by this (divide per_deg2 by it): the fakes ignored the wrel > 0.5 cut (D13)")


def main():
    P = load("phase1_tracks.json")
    vet = {r["name"]: r["verdict"] for r in load("phase1_vet.json")["tracks"]}
    fk = []
    for p in sorted(glob.glob(os.path.join(DATA, "tiles", "tile_*.json"))):
        fk += json.load(open(p)).get("fakes", [])
    E, N = efficiency(fk)
    # D13: count only tracks whose earliest detection lies in the searched area (>= 3 full-depth stacks, the
    # same test that placed the fakes and measures the area)
    from matplotlib.path import Path
    M = importlib.import_module("08_motion")
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    SP = [dict(paths=[Path(np.array(f["poly"])) for f in o["vis"]], nfr=len(o["vis"])) for o in inv.values()
          if o["stk"] and o["wgt"]]
    SPD = [dict(paths=[Path(np.array(f["poly"])) for f in inv[o]["vis"]], nfr=len(inv[o]["vis"])) for o in DEV]
    objs, outside = [], []
    for t in P["tracks"]:
        if not (t.get("ident") or vet.get(t["name"]) == "kept"):
            continue
        d0 = min(t["dets"], key=lambda d: d["jd"])
        if sum(int(M.covered(s, [d0["ra"]], [d0["dec"]])[0]) for s in SP) < 3:
            outside.append(t["name"])
            continue
        m = float(np.mean(t["mags"]))
        d0 = min(t["dets"], key=lambda d: d["jd"])
        e = eps_of(E, m, t["rate"])
        in_dev = any(M.covered(s, [d0["ra"]], [d0["dec"]])[0] for s in SPD)
        objs.append(dict(name=t["name"], ident=(t.get("ident") or {}).get("name"), mag=round(m, 2), rate=t["rate"],
                         in_dev=bool(in_dev),
                         beta=round(float(ecl_lat(d0["ra"], d0["dec"])[0]), 2),
                         eps=None if not np.isfinite(e) else round(float(e), 3)))
    # area searched: covered by >= 3 stacks at full depth, with the search's own test (08_motion.covered, as in
    # 15_tiles.core_area, where the fakes were also placed), tile by tile over each tile's core RA range; the
    # inventory coverage grid counts any frame overlap and gives a larger, inconsistent area (17.25 deg2)
    ra, de, cell, dev = searched_grid(dev_flag=True)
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
    # PHASE1_PLAN 1: the same statistics without the phase-0 development set (sky covered by any of its 10 stacks)
    a_nd = float((~dev).sum() * cell)
    res["excluding_dev"] = dict(area_deg2=round(a_nd, 3), n=sum(1 for o in objs if not o["in_dev"]),
                                cum=nlt([o for o in objs if not o["in_dev"]], a_nd))
    res["outside_area"] = dict(n=len(outside), names=outside,
                               note="identified or kept tracks whose earliest detection is outside the searched "
                                    "area; not counted (D13)")
    res["wrel_completeness"] = wrel_completeness()
    f = res["vetting_completeness"]["value"] * res["wrel_completeness"]["value"]
    res["combined_completeness"] = round(f, 4)
    for r in res["all"]:
        r["per_deg2_final"] = round(r["per_deg2"] / f, 3) if r["per_deg2"] else None
        r["err_final"] = round(r["err"] / f, 3) if r["err"] else None
    log("area >=3 obs", round(area_tot, 2), "deg2;", len(objs), "objects;",
        [(r["m"], r["n_raw"], r["per_deg2"]) for r in res["all"]])
    save("density.json", dict(note="N(<m) per deg2 of TNO-like slow movers (<= 1\"/h), efficiency-corrected with "
                                   "the per-tile fakes; VIS AB.",
                              mag_bins=MBINS.tolist(), rate_bins=VBINS.tolist(),
                              efficiency=np.where(np.isfinite(E), np.round(E, 3), None).tolist(), n_fakes=N.tolist(),
                              objects=objs, density=res))


if __name__ == "__main__":
    sys.exit(main())
