"""S2: known distant bodies in the EES area, their positions as seen from
Euclid (Horizons observer 500@-680) at every VIS and NISP frame, which frames
actually contain them, and the phase-0 subset chosen by the rule in
PHASE0_PLAN.md section 2.

Outputs: data/known.json (objects, per-frame predictions), data/subset.json.
"""
import json
import sys
import urllib.parse
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from matplotlib.path import Path

from common import get, load, save, log, SKYBOT, HORIZONS, EUCLID, WORK

CONES = [(7.4, 4.2), (9.8, 4.2), (12.2, 4.2)]   # geocentric 2.6 deg cones cover RA 5-14.6
RADIUS = 2.6
JD_MID = 2460306.0
UNC_MAX = 60.0                                   # arcsec, DECISIONS.md D1
EDGE = 30.0 / 3600                               # footprint margin (deg) from the plan
DISTANT = ("KBO", "Centaur")


def skybot(ra, dec):
    q = urllib.parse.urlencode({"-ep": JD_MID, "-ra": ra, "-dec": dec, "-rd": RADIUS, "-mime": "text",
                                "-output": "all", "-loc": "500", "-filter": "0", "-objFilter": "111",
                                "-from": "ees-phase0"})
    txt = get(SKYBOT + "?" + q).decode()
    hdr, rows = None, []
    for line in txt.splitlines():
        if line.startswith("#"):
            if "Num" in line and "Name" in line:
                hdr = [h.strip() for h in line.lstrip("# ").split("|")]
            continue
        if line.strip() and hdr:
            rows.append(dict(zip(hdr, [p.strip() for p in line.split("|")])))
    return rows


def horizons_cmd(num, name):
    return f"{num};" if num not in ("", "-") else f"DES={name};"


def ephem(num, name, t0="2023-12-23 12:00", t1="2024-01-01 00:00", step="20m"):
    q = {"format": "json", "COMMAND": f"'{horizons_cmd(num, name)}'", "OBJ_DATA": "YES", "MAKE_EPHEM": "YES",
         "EPHEM_TYPE": "OBSERVER", "CENTER": f"'{EUCLID}'", "START_TIME": f"'{t0}'", "STOP_TIME": f"'{t1}'",
         "STEP_SIZE": f"'{step}'", "QUANTITIES": "'1,3,9,19,20,36'", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES",
         "CSV_FORMAT": "YES", "TIME_TYPE": "UT", "CAL_FORMAT": "JD"}
    res = json.loads(get(HORIZONS + "?" + urllib.parse.urlencode(q)).decode())["result"]
    if "$$SOE" not in res:
        raise RuntimeError(res[:800])
    head = res.split("$$SOE")[0].strip().splitlines()[-2]
    cols = [c.strip() for c in head.split(",")]
    out = []
    for line in res.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines():
        v = [c.strip() for c in line.split(",")]
        out.append(dict(zip(cols, v)))
    meta = res.split("$$SOE")[0]
    return cols, out, meta


def fnum(s):
    try:
        return float(s)
    except ValueError:
        return np.nan


def main():
    inv = load("inventory.json")
    rows = {}
    for ra, dec in CONES:
        for r in skybot(ra, dec):
            rows[r["Name"]] = r
    dist = [r for r in rows.values() if r["Class"].split(">")[0] in DISTANT]
    log("SkyBoT: %d bodies in cones, %d KBO/Centaur" % (len(rows), len(dist)))

    frames = [(o["id"], "VIS", f) for o in inv["obs"] for f in o["vis"]] + \
             [(o["id"], f["band"], f) for o in inv["obs"] for f in o["nisp"]]
    tmid = np.array([f["mjd"] + f["exp"] / 2 / 86400 + 2400000.5 for _, _, f in frames])

    def one(r):
        try:
            cols, eph, meta = ephem(r["Num"], r["Name"])
        except Exception as e:  # noqa: BLE001
            return r, None, str(e)[:300]
        return r, eph, None

    objs = []
    with ThreadPoolExecutor(4) as ex:
        for r, eph, err in ex.map(one, dist):
            if err:
                log("Horizons failed for", r["Name"], err.splitlines()[0] if err else "")
                objs.append(dict(name=r["Name"], num=r["Num"], cls=r["Class"], V=fnum(r["Mv"]), error=err))
                continue
            jd = np.array([float(e["Date_________JDUT"]) for e in eph])
            ra = np.array([fnum(e["R.A.___(ICRF)"]) for e in eph])
            de = np.array([fnum(e["DEC____(ICRF)"]) for e in eph])
            ra = np.degrees(np.unwrap(np.radians(ra)))
            k = lambda name: np.array([fnum(e[name]) for e in eph])  # noqa: E731
            dra, ddec, vmag = k("dRA*cosD"), k("d(DEC)/dt"), k("APmag")
            smaa = np.hypot(k("RA_3sigma"), k("DEC_3sigma"))
            delta, rh = k("delta"), k("r")
            P = lambda x: np.interp(tmid, jd, x)  # noqa: E731  (20-min step; TNO curvature negligible)
            pra, pde = P(ra) % 360, P(de)
            hits = []
            for (oid, band, f), a, d, t in zip(frames, pra, pde, tmid):
                p = np.array(f["poly"])
                # local tangent plane at the prediction, degrees
                x = (p[:, 0] - a) * np.cos(np.radians(d))
                y = p[:, 1] - d
                path = Path(np.column_stack([x, y]))
                inside = path.contains_point((0, 0))
                # distance from the prediction to the polygon outline
                seg = np.column_stack([x, y, np.roll(x, -1), np.roll(y, -1)])
                dx, dy = seg[:, 2] - seg[:, 0], seg[:, 3] - seg[:, 1]
                u = np.clip(-(seg[:, 0] * dx + seg[:, 1] * dy) / (dx * dx + dy * dy), 0, 1)
                dedge = np.min(np.hypot(seg[:, 0] + u * dx, seg[:, 1] + u * dy))
                if inside or dedge < EDGE:
                    hits.append(dict(obs=oid, band=band, file=f["file"], jd=round(t, 6), ra=round(a, 7),
                                     dec=round(d, 7), inside=bool(inside), edge_arcsec=round(dedge * 3600, 1)))
            i0 = np.argmin(abs(jd - JD_MID))
            objs.append(dict(
                name=r["Name"], num=r["Num"], cls=r["Class"], V=round(float(np.nanmedian(vmag)), 2),
                rate_arcsec_h=round(float(np.hypot(dra[i0], ddec[i0])), 3),
                dra=round(float(dra[i0]), 3), ddec=round(float(ddec[i0]), 3),
                unc3_arcsec=round(float(np.nanmax(smaa)), 3) if np.isfinite(smaa).any() else None,
                delta_au=round(float(delta[i0]), 3), r_au=round(float(rh[i0]), 3),
                n_vis_frames=sum(h["band"] == "VIS" and h["inside"] for h in hits),
                vis_obs=sorted({h["obs"] for h in hits if h["band"] == "VIS" and h["inside"]}),
                hits=hits, track=dict(jd=jd[::6].round(5).tolist(), ra=(ra[::6] % 360).round(6).tolist(),
                                      dec=de[::6].round(6).tolist())))
            log(f"{r['Name']:<14} V={objs[-1]['V']:5.2f} rate {objs[-1]['rate_arcsec_h']:6.3f}\"/h "
                f"unc3 {objs[-1]['unc3_arcsec']}\"  VIS obs {len(objs[-1]['vis_obs'])}")
    inside = [o for o in objs if o.get("vis_obs")]
    # DECISIONS.md D1: a body is a recovery target only if its 3-sigma prediction
    # uncertainty is <= UNC_MAX; the others are kept in known.json but not targeted.
    for o in objs:
        o["target"] = bool(o.get("vis_obs")) and o.get("unc3_arcsec") is not None and o["unc3_arcsec"] <= UNC_MAX
    log("known distant bodies inside >=1 VIS observation:", len(inside))
    save("known.json", dict(note="positions: JPL Horizons, observer Euclid (500@-680), astrometric ICRF, "
                                 "interpolated to frame mid-exposure (start + exp/2, UTC)",
                            objects=objs))
    choose_subset(inv, [o for o in objs if o["target"]])


def choose_subset(inv, objs):
    """Rule from PHASE0_PLAN.md section 2."""
    obs = {o["id"]: o for o in inv["obs"] if o["stk"]}
    cov = {o["name"]: set(o["vis_obs"]) & set(obs) for o in objs}
    vmag = {o["name"]: o["V"] for o in objs}
    nb = {}
    for p in inv["pairs"]:
        if p["a"] in obs and p["b"] in obs and p["deg2"] >= 0.05:
            nb.setdefault(p["a"], set()).add(p["b"])
            nb.setdefault(p["b"], set()).add(p["a"])
    size = lambda S: sum(s for k in S for _, s in obs[k]["stk"] + obs[k]["wgt"])  # noqa: E731

    def score(S):
        n3 = [n for n, c in cov.items() if len(c & S) >= 3]
        t = [obs[k]["tmid_mjd"] for k in S]
        return len(n3), any(vmag[n] >= 24.5 for n in n3), (max(t) - min(t)) * 24, n3

    best = None
    for seed in obs:
        S = {seed}
        while len(S) < 10:
            cand = set().union(*(nb.get(k, set()) for k in S)) - S
            if not cand:
                break
            gain = lambda k: (sum(min(len(c & (S | {k})), 3) for c in cov.values())  # noqa: E731
                              - sum(min(len(c & S), 3) for c in cov.values()))
            k = max(sorted(cand), key=lambda k: (gain(k), -size({k})))
            if gain(k) <= 0 and len(S) >= 6:
                break
            S.add(k)
        if len(S) < 6:
            continue
        n, faint, span, n3 = score(S)
        key = (n >= 4 and faint, n, span, -size(S))
        if best is None or key > best[0]:
            best = (key, sorted(S), n3)
    key, S, n3 = best
    t = sorted((obs[k]["tmid_mjd"], k) for k in S)
    log("subset:", S, " TNOs with >=3 obs:", n3, " faint>=24.5:", key[0], " span %.1f h" % key[2],
        " STK+WGT %.1f GB" % (-key[3] / 1e9))
    save("subset.json", dict(rule="PHASE0_PLAN.md section 2", obs=S,
                             order_by_time=[k for _, k in t],
                             tmid_mjd={k: obs[k]["tmid_mjd"] for k in S},
                             targets=n3, targets_V={n: vmag[n] for n in n3},
                             span_h=round(key[2], 2), stk_wgt_gb=round(-key[3] / 1e9, 2),
                             rule_satisfied=bool(key[0])))


if __name__ == "__main__":
    sys.exit(main())
