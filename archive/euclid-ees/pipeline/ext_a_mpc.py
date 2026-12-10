"""PLAN_EXT step A: compare the phase-0 tracks with known distant objects (SBDB + Horizons)
and with the MPC Isolated Tracklet File (ITF).

usage: python3 ext_a_mpc.py sbdb     # A1-A2 (needs work/sbdb.json)
       python3 ext_a_mpc.py itf      # A3 (needs work/itf/itf.txt.gz)
       python3 ext_a_mpc.py merge    # A4 -> data/mpc_match.json
"""
import concurrent.futures as cf
import gzip
import json
import os
import sys
import urllib.parse

import numpy as np

from common import HORIZONS, WORK, get, log, save
from ext_common import AS, Observers, fit_track, offsets, radec_to_u, tracks, u_to_radec

CEN = (12.85, 5.63)
EPS = np.radians(23.43928)
K = 0.01720209895   # Gaussian constant (AU^1.5/day)


def kepler_pos(r, jd):
    """Heliocentric equatorial position (AU) from SBDB elements by two-body propagation."""
    a, e, i, om, w = (float(r[k]) for k in ("a", "e", "i", "om", "w"))
    i, om, w = np.radians([i, om, w])
    q = float(r["q"])
    if e < 1:
        n = K / a ** 1.5
        if r["ma"] is not None:
            M = np.radians(float(r["ma"])) + n * (jd - float(r["epoch"]))
        else:
            M = n * (jd - float(r["tp"]))
        M = (M + np.pi) % (2 * np.pi) - np.pi
        E = M
        for _ in range(50):
            E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        x, y = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E)
    else:
        aa = q / (e - 1)
        n = K / aa ** 1.5
        M = n * (jd - float(r["tp"]))
        H = np.arcsinh(M / e) if e > 1 else 0
        for _ in range(100):
            H = H - (e * np.sinh(H) - H - M) / (e * np.cosh(H) - 1)
        x, y = aa * (e - np.cosh(H)), aa * np.sqrt(e * e - 1) * np.sinh(H)
    co, so, ci, si, cw, sw = np.cos(om), np.sin(om), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    P = np.array([co * cw - so * sw * ci, so * cw + co * sw * ci, sw * si])
    Q = np.array([-co * sw - so * cw * ci, -so * sw + co * cw * ci, cw * si])
    v = x * P + y * Q
    ce, se = np.cos(EPS), np.sin(EPS)
    return np.array([v[0], ce * v[1] - se * v[2], se * v[1] + ce * v[2]])


def sep_deg(ra1, de1, ra2, de2):
    return np.degrees(np.arccos(np.clip(radec_to_u(ra1, de1) @ radec_to_u(ra2, de2), -1, 1)))


def horizons_obj(spk, jds):
    q = {"format": "json", "COMMAND": f"'DES={spk};'", "CENTER": "'500@-680'", "EPHEM_TYPE": "OBSERVER",
         "TLIST": " ".join(f"'{j:.6f}'" for j in jds), "TIME_TYPE": "UT", "QUANTITIES": "'1,3,9,20,36,37,39'",
         "CSV_FORMAT": "YES", "OBJ_DATA": "NO", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES"}
    res = json.loads(get(HORIZONS + "?" + urllib.parse.urlencode(q), timeout=120).decode())
    txt = res.get("result", "")
    if "$$SOE" not in txt:
        return dict(error=txt[:400])
    hdr = txt.split("$$SOE")[0].strip().splitlines()[-2]
    cols = [c.strip() for c in hdr.split(",")]
    out = []
    for l in txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines():
        v = [x.strip() for x in l.split(",")]
        out.append(dict(zip(cols, v)))
    return dict(rows=out)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def run_sbdb():
    d = json.load(open(os.path.join(WORK, "sbdb.json")))
    rows = [dict(zip(d["fields"], r)) for r in d["data"]]
    O = Observers()
    jd = 2460309.5
    rE = O.pos("euclid", jd)[0]
    sel, nominal = [], {}
    for r in rows:
        try:
            X = kepler_pos(r, jd)
        except Exception as ex:      # missing elements
            nominal[r["spkid"]] = dict(err=str(ex))
            sel.append((r, None))
            continue
        ra, de = u_to_radec(X - rE)
        s = float(sep_deg(ra, de, *CEN))
        cc = r["condition_code"]
        poor = cc is None or int(cc) >= 6 or fnum(r["data_arc"]) < 365
        nominal[r["spkid"]] = s
        if s <= 10 or (poor and s <= 60):
            sel.append((r, s))
    log(f"SBDB {len(rows)} objects; sent to Horizons: {len(sel)} "
        f"(<=10 deg: {sum(1 for _, s in sel if s is not None and s <= 10)})")
    T = tracks()
    jds = sorted({round(t["epochs"][0]["jd"], 6) for t in T.values()})
    out = {}

    def one(rs):
        r, s = rs
        try:
            return r, s, horizons_obj(r["spkid"], jds)
        except Exception as ex:
            return r, s, dict(error=str(ex))

    with cf.ThreadPoolExecutor(3) as ex:
        for k, (r, s, h) in enumerate(ex.map(one, sel)):
            out[r["spkid"]] = dict(name=r["full_name"].strip(), cc=r["condition_code"], arc=r["data_arc"],
                                   nobs=r["n_obs_used"], H=r["H"], a=r["a"], q=r["q"], nominal_sep_deg=s, hz=h)
            if k % 50 == 0:
                log(k, len(sel))
    json.dump(dict(jds=jds, n_sbdb=len(rows), n_sent=len(sel), objects=out),
              open(os.path.join(WORK, "a1_horizons.json"), "w"))
    match_sbdb()


def match_sbdb():
    z = json.load(open(os.path.join(WORK, "a1_horizons.json")))
    T = tracks()
    res = {}
    nerr = sum(1 for o in z["objects"].values() if "rows" not in o["hz"])
    for n, t in T.items():
        e0 = t["epochs"][0]
        jd0 = round(e0["jd"], 6)
        ra0, de0 = e0["ra"], e0["dec"]
        a = np.radians(t["pa"])
        vc = np.array([t["rate"] * np.sin(a), t["rate"] * np.cos(a)])
        near = []
        for spk, o in z["objects"].items():
            if "rows" not in o["hz"]:
                continue
            k = z["jds"].index(jd0)
            row = o["hz"]["rows"][k]
            ra, de = fnum(row.get("R.A.___(ICRF)")), fnum(row.get("DEC____(ICRF)"))
            if not np.isfinite(ra):
                continue
            dx, dy = offsets(ra0, de0, ra, de)          # candidate minus object (arcsec, E/N)
            sma, smi, th = fnum(row.get("SMAA_3sig")), fnum(row.get("SMIA_3sig")), fnum(row.get("Theta"))
            if not np.isfinite(sma):
                sma = smi = np.inf
                th = 0.0
            # ellipse: theta = position angle of the major axis, east of north
            t_ = np.radians(th)
            ma = np.array([np.sin(t_), np.cos(t_)])
            mi = np.array([np.cos(t_), -np.sin(t_)])
            pa_, pi_ = dx * ma[0] + dy * ma[1], dx * mi[0] + dy * mi[1]
            A, B = sma + 2.0, smi + 2.0
            r2 = (pa_ / A) ** 2 + (pi_ / B) ** 2 if np.isfinite(A) else 0.0
            # rates: dRA*cosD (arcsec/h), d(DEC)/dt
            vo = np.array([fnum(row.get("dRA*cosD")), fnum(row.get("d(DEC)/dt"))])
            dv = float(np.hypot(*(vc - vo)))
            dpa = float(abs((np.degrees(np.arctan2(vo[0], vo[1])) - t["pa"] + 180) % 360 - 180))
            sep = float(np.hypot(dx, dy))
            near.append(dict(spkid=spk, name=o["name"], sep_arcsec=round(sep, 1), smaa3=sma if np.isfinite(sma) else None,
                             smia3=smi if np.isfinite(smi) else None, theta=th, ell_r=round(float(np.sqrt(r2)), 3),
                             rate=round(float(np.hypot(*vo)), 4), dv=round(dv, 4), dpa=round(dpa, 1),
                             vmag=fnum(row.get("APmag")),
                             delta=fnum(row.get("delta")), inside=bool(r2 <= 1),
                             match=bool(r2 <= 1 and dv < 0.05 and dpa < 20)))
        near.sort(key=lambda x: (x["ell_r"], x["sep_arcsec"]))
        res[n] = dict(n=n, ident=t["ident"], jd0=jd0, ra=ra0, dec=de0, rate=t["rate"], pa=t["pa"],
                      matches=[x for x in near if x["match"]], inside=[x for x in near if x["inside"]][:10],
                      nearest=near[:3], nearest_sep=sorted(near, key=lambda x: x["sep_arcsec"])[:3])
    json.dump(dict(n_sbdb=z["n_sbdb"], n_sent=z["n_sent"], n_hz_error=nerr, tracks=res),
              open(os.path.join(WORK, "a2_match.json"), "w"), indent=1)
    for n, r in res.items():
        log(n, r["ident"], "matches:", [(m["name"], m["sep_arcsec"], m["dv"], m["dpa"]) for m in r["matches"]],
            "inside:", len(r["inside"]), "nearest:", [(m["name"], m["sep_arcsec"], m["ell_r"]) for m in r["nearest"][:2]])


# ---------------------------------------------------------------- ITF

def parse80(l):
    if len(l) < 80 or l[14] in "svr":
        return None
    try:
        y, m, dd = int(l[15:19]), int(l[20:22]), float(l[23:32])
        h, mi, s = float(l[32:34]), float(l[35:37]), float(l[38:44])
        sg = -1 if l[44] == "-" else 1
        dg, dm, ds = float(l[45:47]), float(l[48:50]), float(l[51:56])
    except ValueError:
        return None
    from astropy.time import Time
    jd = Time(f"{y:04d}-{m:02d}-01", scale="utc").jd + dd - 1
    return dict(trk=l[5:12].strip(), pdes=l[0:12].strip(), note2=l[14], jd=jd, ra=15 * (h + mi / 60 + s / 3600),
                dec=sg * (dg + dm / 60 + ds / 3600), mag=l[65:70].strip(), band=l[70], stn=l[77:80], line=l.rstrip("\n"))


def run_itf():
    p = os.path.join(WORK, "itf", "itf.txt.gz")
    keep, n = [], 0
    for raw in gzip.open(p, "rt", errors="replace"):
        n += 1
        if raw[15:19] not in ("2023", "2024"):
            continue
        ymd = raw[15:25]
        if not ("2023 12 20" <= ymd <= "2024 01 10"):
            continue
        o = parse80(raw)
        if o and 10 <= o["ra"] <= 15 and 3 <= o["dec"] <= 8:
            keep.append(o)
    log(f"ITF lines {n}; in window+box: {len(keep)}")
    json.dump(dict(n_lines=n, obs=keep), open(os.path.join(WORK, "itf_sub.json"), "w"))
    match_itf()


def match_itf():
    z = json.load(open(os.path.join(WORK, "itf_sub.json")))
    obs = z["obs"]
    O = Observers()
    T = tracks()
    grid = np.geomspace(15, 150, 25)
    jd = np.array([o["jd"] for o in obs])
    ra = np.array([o["ra"] for o in obs])
    de = np.array([o["dec"] for o in obs])
    # tracklets: same trkSub + station + night
    groups = {}
    for i, o in enumerate(obs):
        groups.setdefault((o["trk"], o["stn"], int(o["jd"] - 0.3)), []).append(i)
    res = {}
    for n, t in T.items():
        best = np.full(len(obs), np.inf)
        bestD = np.zeros(len(obs))
        rates = {}
        for D in grid:
            b, p, cov, chi2, dof = fit_track(O, t, D)
            if len(obs) == 0:
                break
            r, d = b.radec(p, "geo", jd)
            dx, dy = offsets(ra, de, r, d)
            s = np.hypot(dx, dy) / 60
            better = s < best
            best[better], bestD[better] = s[better], D
            rates[D] = b
            rates[(D, "p")] = p
        near = np.where(best <= 10)[0]
        hits = []
        for key, idx in groups.items():
            idx = [i for i in idx if i in set(near)]
            if not idx:
                continue
            ii = groups[key]
            item = dict(trk=key[0], stn=key[1], n=len(ii), jd=[obs[i]["jd"] for i in ii],
                        min_sep_arcmin=round(float(best[idx].min()), 2), D_at_min=float(bestD[idx][np.argmin(best[idx])]),
                        lines=[obs[i]["line"] for i in ii])
            if len(ii) >= 2:
                jj = np.array([obs[i]["jd"] for i in ii])
                dt = (jj - jj.mean()) * 24
                ox, oy = offsets(ra[ii], de[ii], ra[ii][0], de[ii][0])
                if np.ptp(dt) > 0:
                    vx, vy = np.polyfit(dt, ox, 1)[0], np.polyfit(dt, oy, 1)[0]
                    srate = 0.2 * np.sqrt(2) / np.ptp(dt)
                    D = item["D_at_min"]
                    b, p = rates[D], rates[(D, "p")]
                    r2, d2 = b.radec(p, "geo", np.array([jj.mean() - 0.5 / 24, jj.mean() + 0.5 / 24]))
                    px, py = offsets(r2[1], d2[1], r2[0], d2[0])
                    pv = np.array([float(px), float(py)])
                    dv = float(np.hypot(vx - pv[0], vy - pv[1]))
                    dpa = float(abs((np.degrees(np.arctan2(vx, vy) - np.arctan2(pv[0], pv[1])) + 180) % 360 - 180))
                    item.update(rate=round(float(np.hypot(vx, vy)), 3), pa=round(float(np.degrees(np.arctan2(vx, vy)) % 360), 1),
                                pred_rate=round(float(np.hypot(*pv)), 3), pred_pa=round(float(np.degrees(np.arctan2(*pv)) % 360), 1),
                                dv=round(dv, 3), dpa=round(dpa, 1), sig_rate=round(float(srate), 3),
                                suspect=bool(dv < max(0.05, 2 * srate) and dpa < 20))
            hits.append(item)
        hits.sort(key=lambda h: h["min_sep_arcmin"])
        res[n] = dict(n=n, ident=t["ident"], n_near=len(hits), suspects=[h for h in hits if h.get("suspect")], near=hits[:20])
        log(n, t["ident"], "ITF obs within 10':", int(len(near)), "tracklets:", len(hits),
            "suspects:", [(h["trk"], h["stn"], h["min_sep_arcmin"], h["dv"], h["dpa"]) for h in hits if h.get("suspect")])
    json.dump(dict(n_lines=z["n_lines"], n_window_box=len(obs), tracks=res),
              open(os.path.join(WORK, "a3_itf.json"), "w"), indent=1)


def merge():
    a2 = json.load(open(os.path.join(WORK, "a2_match.json")))
    a3 = json.load(open(os.path.join(WORK, "a3_itf.json")))
    out = []
    for n, t in tracks().items():
        m, i = a2["tracks"][str(n)], a3["tracks"][str(n)]
        if m["matches"]:
            st = "可能对应 " + ", ".join(x["name"] for x in m["matches"])
        elif i["suspects"]:
            st = "ITF 有疑似 " + ", ".join(f"{x['trk']}@{x['stn']}" for x in i["suspects"])
        else:
            st = "无对应"
        out.append(dict(n=n, ident=t["ident"], status=st, sbdb_matches=m["matches"], sbdb_inside_3sigma=m["inside"],
                        sbdb_nearest=m["nearest"], sbdb_nearest_on_sky=m["nearest_sep"], itf_suspects=i["suspects"],
                        itf_tracklets_within_10arcmin=i["n_near"], itf_near=i["near"][:5]))
    save("mpc_match.json", dict(
        note="PLAN_EXT step A. SBDB a>25 or q>15, Horizons observer 500@-680 at each track's first epoch; "
             "ITF (MPC isolated tracklet file, downloaded 2026-12-10) 2023-12-20..2024-01-10. Nothing was submitted to the MPC.",
        n_sbdb=a2["n_sbdb"], n_horizons=a2["n_sent"], n_horizons_error=a2["n_hz_error"],
        itf_lines=a3["n_lines"], itf_in_window_box=a3["n_window_box"], tracks=out))


if __name__ == "__main__":
    dict(sbdb=run_sbdb, match=match_sbdb, itf=run_itf, itfmatch=match_itf, merge=merge)[sys.argv[1]]()
