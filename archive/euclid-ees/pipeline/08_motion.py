"""S9: blind moving-object search across the subset stacks (rehearsal).

Per-stack position error for point sources, from the empirical 66306-66309
comparison (data/motion.json 'error_model'):
    sigma1(snr) = sqrt((A / snr)^2 + B^2),  A = 120 mas, B = 4.8 mas (per coordinate)

Detections used: S/N >= 5, SEP flag <= 1, coverage wrel > 0.5, point-like (fr < FR_MAX).

Tier 1 (>= ~0.05"/h): a detection is 'static' if another stack taken >= 1 h
apart, and covering that position, has any source within
max(5 * sigma_pair, 0.05"). Non-static detections are linked: every pair
(a, b) in two stacks with rate 0.02-10"/h and consistent flux predicts a
position in each other covering stack; tracks with >= 3 detections whose
linear fit is acceptable are kept.

Tier 2 (slow, 0.005-0.1"/h): point sources with a counterpart within 0.4" in
>= 2 other stacks; a linear-motion fit with rate significance >= 6 sigma.

Every candidate is compared with the known bodies (data/known.json) and with
a SkyBoT list of all known bodies (geocentric, so a 1.5' match radius).

usage: python3 euclid-ees/pipeline/08_motion.py
Output: data/motion.json
"""
import os
import sys
import urllib.parse

import numpy as np
from matplotlib.path import Path
from scipy.spatial import cKDTree

from common import SKYBOT, WORK, get, load, log, save

A_MAS, B_MAS = 120.0, 4.8
FR_MAX = 1.45
SNR_MIN = 5.0
VMIN, VMAX = 0.02, 10.0            # arcsec/h (tier 1)
TOL_EXTRA = 0.05                   # arcsec added to the 4-sigma linking tolerance
MAG_TOL = 0.5                      # mag, plus 3 sigma, between detections of one track


def sigma1(snr):
    return np.sqrt((A_MAS / snr) ** 2 + B_MAS ** 2) / 1000.0     # arcsec


def unitvec(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])


def chord(arcsec):
    return 2 * np.sin(np.radians(arcsec / 3600) / 2)


def local(ra, dec, ra0, dec0):
    """Gnomonic offsets (arcsec) of (ra, dec) about (ra0, dec0)."""
    a, d = np.radians(ra), np.radians(dec)
    a0, d0 = np.radians(ra0), np.radians(dec0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    x = np.cos(d) * np.sin(a - a0) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
    return np.degrees(x) * 3600, np.degrees(y) * 3600


def load_stacks(inv, sub):
    S = []
    for oid in sub:
        p = os.path.join(WORK, "cat", oid + ".npz")
        if not os.path.exists(p):
            continue
        c = dict(np.load(p))
        if "ra_c" not in c:
            continue
        snr = c["flux"] / c["fluxerr"]
        use = (snr >= SNR_MIN) & (c["flag"] <= 1) & (c["wrel"] > 0.5) & (c["fr"] < FR_MAX) & np.isfinite(c["mag"])
        S.append(dict(id=oid, t=float(c["epoch_jd"][0]), c=c, snr=snr, use=use,
                      tree=cKDTree(unitvec(c["ra_c"], c["dec_c"])),
                      paths=[Path(np.array(f["poly"])) for f in inv[oid]["vis"]],
                      nfr=len(inv[oid]["vis"])))
    S.sort(key=lambda s: s["t"])
    return S


def covered(s, ra, dec, need=5):
    pts = np.column_stack([ra, dec])
    n = np.zeros(len(pts), int)
    for p in s["paths"]:
        n += p.contains_points(pts)
    return n >= min(need, s["nfr"])


def static_flags(S):
    """Tier-1 static test for every used detection."""
    for i, s in enumerate(S):
        c, idx = s["c"], np.where(s["use"])[0]
        st = np.zeros(len(idx), bool)
        ncov = np.zeros(len(idx), int)
        r = np.maximum(5 * np.sqrt(2) * sigma1(s["snr"][idx]), 0.05)
        U = unitvec(c["ra_c"][idx], c["dec_c"][idx])
        for j, s2 in enumerate(S):
            if j == i or abs(s2["t"] - s["t"]) < 1 / 24:
                continue
            cv = covered(s2, c["ra_c"][idx], c["dec_c"][idx])
            ncov += cv
            d, _ = s2["tree"].query(U, distance_upper_bound=chord(0.6))
            st |= cv & (d <= chord(r))
        s["static"] = np.zeros(len(c["ra"]), bool)
        s["static"][idx] = st
        s["ncov_other"] = np.zeros(len(c["ra"]), int)
        s["ncov_other"][idx] = ncov
        s["nonstatic"] = s["use"] & ~s["static"] & (s["ncov_other"] >= 1)
        log(s["id"], "used", int(s["use"].sum()), "non-static (covered elsewhere)", int(s["nonstatic"].sum()))


def fit_track(pts):
    """pts: list of (t_h, x, y, sig). Weighted linear fit; returns rate vector, chi2, dof, residuals."""
    t = np.array([p[0] for p in pts])
    x = np.array([p[1] for p in pts])
    y = np.array([p[2] for p in pts])
    s = np.array([p[3] for p in pts])
    W = 1 / s ** 2
    T = np.column_stack([np.ones_like(t), t])
    out = []
    chi2 = 0.0
    cov = np.linalg.inv(T.T @ (T * W[:, None]))
    for v in (x, y):
        beta = cov @ (T.T @ (W * v))
        res = v - T @ beta
        chi2 += float((W * res ** 2).sum())
        out.append((beta, res))
    vx, vy = out[0][0][1], out[1][0][1]
    evx = np.sqrt(cov[1, 1])
    return dict(vx=vx, vy=vy, ev=evx, chi2=chi2, dof=2 * len(t) - 4,
                res=np.hypot(out[0][1], out[1][1]).tolist())


def tier1(S):
    tracks = {}
    for i, a in enumerate(S):
        ia = np.where(a["nonstatic"])[0]
        if len(ia) == 0:
            continue
        for j in range(i + 1, len(S)):
            b = S[j]
            dt = (b["t"] - a["t"]) * 24
            if dt < 1:
                continue
            ib = np.where(b["nonstatic"])[0]
            if len(ib) == 0:
                continue
            tb = cKDTree(unitvec(b["c"]["ra_c"][ib], b["c"]["dec_c"][ib]))
            Ua = unitvec(a["c"]["ra_c"][ia], a["c"]["dec_c"][ia])
            pairs = tb.query_ball_point(Ua, chord(VMAX * dt))
            for ka, lst in enumerate(pairs):
                p = ia[ka]
                ra0, de0 = a["c"]["ra_c"][p], a["c"]["dec_c"][p]
                for kb in lst:
                    q = ib[kb]
                    bx, by = local(b["c"]["ra_c"][q], b["c"]["dec_c"][q], ra0, de0)
                    v = np.hypot(bx, by) / dt
                    if v < VMIN:
                        continue
                    ma, mb = a["c"]["mag"][p], b["c"]["mag"][q]
                    if abs(ma - mb) > MAG_TOL + 3 * np.hypot(a["c"]["magerr"][p], b["c"]["magerr"][q]):
                        continue
                    pts = [(0.0, 0.0, 0.0, sigma1(a["snr"][p]), a["id"], int(p)),
                           (dt, bx, by, sigma1(b["snr"][q]), b["id"], int(q))]
                    for k, s3 in enumerate(S):
                        if k in (i, j):
                            continue
                        t3 = (s3["t"] - a["t"]) * 24
                        px, py = bx / dt * t3, by / dt * t3
                        # predicted sky position
                        dra = px / 3600 / np.cos(np.radians(de0))
                        pra, pde = ra0 + dra, de0 + py / 3600
                        if not covered(s3, [pra], [pde])[0]:
                            continue
                        lever = abs(t3) / dt
                        tol = 4 * np.hypot(sigma1(a["snr"][p]), sigma1(b["snr"][q])) * (1 + lever) + TOL_EXTRA
                        hits = s3["tree"].query_ball_point(unitvec([pra], [pde])[0], chord(tol))
                        best = None
                        for h in hits:
                            if not s3["nonstatic"][h]:
                                continue
                            hx, hy = local(s3["c"]["ra_c"][h], s3["c"]["dec_c"][h], ra0, de0)
                            dd = np.hypot(hx - px, hy - py)
                            if best is None or dd < best[0]:
                                best = (dd, h, hx, hy)
                        if best is not None:
                            h = best[1]
                            if abs(s3["c"]["mag"][h] - ma) > MAG_TOL + 3 * np.hypot(a["c"]["magerr"][p], s3["c"]["magerr"][h]):
                                continue
                            pts.append((t3, best[2], best[3], sigma1(s3["snr"][h]), s3["id"], int(h)))
                    if len(pts) < 3:
                        continue
                    key = tuple(sorted((x[4], x[5]) for x in pts))
                    if key in tracks:
                        continue
                    f = fit_track(pts)
                    from scipy.stats import chi2 as C2
                    pval = float(C2.sf(f["chi2"], max(f["dof"], 1)))
                    if pval < 1e-3:
                        continue
                    tracks[key] = dict(tier=1, dets=[dict(obs=x[4], i=x[5], t_h=round(x[0], 4)) for x in pts],
                                       ra0=float(ra0), dec0=float(de0), t0=a["t"],
                                       rate=round(float(np.hypot(f["vx"], f["vy"])), 4),
                                       pa=round(float(np.degrees(np.arctan2(f["vx"], f["vy"]))), 2),
                                       chi2=round(f["chi2"], 2), dof=f["dof"], pval=round(pval, 4),
                                       mags=[round(float(next(s for s in S if s["id"] == x[4])["c"]["mag"][x[5]]), 2) for x in pts])
    # drop tracks that are subsets of longer ones
    keys = sorted(tracks, key=len, reverse=True)
    used, out = set(), []
    for k in keys:
        if any(d in used for d in k):
            continue
        used.update(k)
        out.append(tracks[k])
    return out


def tier2(S):
    out = []
    for i, a in enumerate(S):
        ia = np.where(a["use"] & a["static"] & (a["snr"] >= 8))[0]
        Ua = unitvec(a["c"]["ra_c"][ia], a["c"]["dec_c"][ia])
        partners = []
        for j, b in enumerate(S):
            if j <= i:
                continue
            d, q = b["tree"].query(Ua, distance_upper_bound=chord(0.4))
            partners.append((b, d, q))
        for n, p in enumerate(ia):
            ra0, de0 = a["c"]["ra_c"][p], a["c"]["dec_c"][p]
            pts = [(0.0, 0.0, 0.0, sigma1(a["snr"][p]), a["id"], int(p))]
            for b, d, q in partners:
                if np.isfinite(d[n]):
                    k = q[n]
                    if not b["use"][k]:
                        continue
                    bx, by = local(b["c"]["ra_c"][k], b["c"]["dec_c"][k], ra0, de0)
                    pts.append(((b["t"] - a["t"]) * 24, bx, by, sigma1(b["snr"][k]), b["id"], int(k)))
            if len(pts) < 3:
                continue
            f = fit_track(pts)
            v = np.hypot(f["vx"], f["vy"])
            if v < 0.005 or v > 0.15 or v / f["ev"] < 6 or f["chi2"] / max(f["dof"], 1) > 3:
                continue
            out.append(dict(tier=2, dets=[dict(obs=x[4], i=x[5], t_h=round(x[0], 4)) for x in pts],
                            ra0=float(ra0), dec0=float(de0), t0=a["t"], rate=round(float(v), 4),
                            rate_sig=round(float(v / f["ev"]), 1),
                            pa=round(float(np.degrees(np.arctan2(f["vx"], f["vy"]))), 2),
                            chi2=round(f["chi2"], 2), dof=f["dof"],
                            mags=[round(float(next(s for s in S if s["id"] == x[4])["c"]["mag"][x[5]]), 2) for x in pts]))
    # a source is seeded from every stack it is in: keep one track per first detection chain
    seen, uniq = set(), []
    for t in sorted(out, key=lambda t: -len(t["dets"])):
        k = {(d["obs"], d["i"]) for d in t["dets"]}
        if k & seen:
            continue
        seen |= k
        uniq.append(t)
    return uniq


def known_bodies(S):
    """SkyBoT (geocentric) bodies of any class near the subset, at the middle epoch."""
    ra = np.concatenate([s["c"]["ra_c"][::200] for s in S])
    de = np.concatenate([s["c"]["dec_c"][::200] for s in S])
    rows = []
    for t_jd in sorted({round(s["t"], 2) for s in S}):
        q = urllib.parse.urlencode({"-ep": t_jd, "-ra": float(np.median(ra)), "-dec": float(np.median(de)),
                                    "-rd": 2.2, "-mime": "text", "-output": "all", "-loc": "500",
                                    "-filter": "0", "-objFilter": "111", "-from": "ees-phase0"})
        txt = get(SKYBOT + "?" + q).decode()
        hdr = None
        for line in txt.splitlines():
            if line.startswith("#"):
                if "Num" in line and "Name" in line:
                    hdr = [h.strip() for h in line.lstrip("# ").split("|")]
                continue
            if line.strip() and hdr:
                r = dict(zip(hdr, [p.strip() for p in line.split("|")]))
                h = r["RA(h)"].split()
                d = r["DE(deg)"].split()
                r["ra"] = (float(h[0]) + float(h[1]) / 60 + float(h[2]) / 3600) * 15
                sgn = -1 if d[0].startswith("-") else 1
                r["dec"] = sgn * (abs(float(d[0])) + float(d[1]) / 60 + float(d[2]) / 3600)
                r["jd"] = t_jd
                rows.append(r)
    return rows


def identify(tracks, S, K, sky):
    """Attach known-body identifications: known.json distant bodies (Euclid-centred predictions,
    match within max(1", 1.2*unc3)) and SkyBoT (geocentric; 1.5' radius, rate check)."""
    byid = {s["id"]: s for s in S}
    for t in tracks:
        d0 = t["dets"][0]
        s = byid[d0["obs"]]
        ra, de, jd = s["c"]["ra_c"][d0["i"]], s["c"]["dec_c"][d0["i"]], s["t"]
        t["ident"] = None
        for k in K:
            hs = [h for h in k.get("hits", []) if h["obs"] == d0["obs"] and h["band"] == "VIS"]
            if not hs:
                continue
            pr = np.interp(jd, [h["jd"] for h in hs], [h["ra"] for h in hs])
            pd = np.interp(jd, [h["jd"] for h in hs], [h["dec"] for h in hs])
            sep = np.hypot((ra - pr) * np.cos(np.radians(de)), de - pd) * 3600
            if sep < max(1.0, 1.2 * (k.get("unc3_arcsec") or 1.0)) and sep < 300:
                t["ident"] = dict(name=k["name"], source="known.json", sep_arcsec=round(float(sep), 2))
        if t["ident"] is None:
            best = None
            for r in sky:
                if abs(r["jd"] - jd) > 0.6:
                    continue
                sep = np.hypot((ra - r["ra"]) * np.cos(np.radians(de)), de - r["dec"]) * 3600
                rr = np.hypot(float(r["dRA(arcsec/h)"]), float(r["dDEC(arcsec/h)"]))
                if abs(rr - t["rate"]) > 0.5 * max(rr, t["rate"]) + 0.05:
                    continue
                if sep < 90 and (best is None or sep < best[0]):
                    best = (sep, r)
            if best:
                r = best[1]
                t["ident_skybot_geocentric"] = dict(name=r["Name"], cls=r["Class"], V=r["Mv"],
                                                    rate=round(float(np.hypot(float(r["dRA(arcsec/h)"]),
                                                                              float(r["dDEC(arcsec/h)"]))), 3),
                                                    sep_arcsec=round(float(best[0]), 1))


def overlap_area(S, need=3):
    """Sky area (deg^2) covered by >= need stacks (on a 20" grid)."""
    ra = np.concatenate([np.array(p.vertices)[:, 0] for s in S for p in s["paths"]])
    de = np.concatenate([np.array(p.vertices)[:, 1] for s in S for p in s["paths"]])
    st = 20 / 3600
    g = np.mgrid[de.min():de.max():st, ra.min():ra.max():st / np.cos(np.radians(de.mean()))]
    pts = np.column_stack([g[1].ravel(), g[0].ravel()])
    n = np.zeros(len(pts), int)
    for s in S:
        n += covered(s, pts[:, 0], pts[:, 1])
    cell = st * st
    return {k: round(float((n >= k).sum() * cell), 4) for k in (1, 2, 3, 4)}


def main():
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    S = load_stacks(inv, load("subset.json")["obs"])
    null = None
    if "--null" in sys.argv:
        # shift stack k (time order) by k*SHIFT" in Dec: real tracks are
        # destroyed, the density and statistics of everything else are kept
        shift = float(sys.argv[sys.argv.index("--null") + 1])
        null = shift
        for k, s in enumerate(S):
            if k > 0:
                sh = k * shift / 3600       # every stack moved by a different amount: no pair stays aligned
                s["c"]["dec_c"] = s["c"]["dec_c"] + sh
                s["tree"] = cKDTree(unitvec(s["c"]["ra_c"], s["c"]["dec_c"]))
                s["paths"] = [Path(p.vertices + np.array([0, sh])) for p in s["paths"]]
    log("stacks:", [s["id"] for s in S])
    static_flags(S)
    t1 = tier1(S)
    log("tier-1 tracks:", len(t1))
    t2 = tier2(S)
    log("tier-2 tracks:", len(t2))
    K = load("known.json")["objects"]
    sky = [] if null is not None else known_bodies(S)
    identify(t1 + t2, S, K, sky)
    area = overlap_area(S)
    res = dict(error_model=dict(A_mas=A_MAS, B_mas=B_MAS, note="per-coordinate sigma of one stack position, "
                                "point sources; from the 66306-66309 comparison (S9 notes in PHASE0_REPORT)"),
               cuts=dict(snr_min=SNR_MIN, fr_max=FR_MAX, vmin=VMIN, vmax=VMAX, mag_tol=MAG_TOL),
               stacks=[dict(id=s["id"], jd=s["t"], used=int(s["use"].sum()), nonstatic=int(s["nonstatic"].sum()))
                       for s in S],
               area_deg2_by_depth=area, tier1=t1, tier2=t2,
               n_known_in_skybot=len(sky))
    if null is not None:
        res["null_shift_arcsec"] = null
        save(f"motion_null_{int(null)}.json", res)
        return
    save("motion.json", res)
    for t in t1 + t2:
        log(t["tier"], len(t["dets"]), "dets rate", t["rate"], "mags", t["mags"], t.get("ident"),
            t.get("ident_skybot_geocentric", {}).get("name"))


if __name__ == "__main__":
    sys.exit(main())
