"""P1-574 Rubin cross-check (see ../PROTOCOL.md, amendments 1 and 2).

Steps:
  fields     DP1/DP2 field centres vs. the predicted path (descriptive)
  coverage   public Rubin visit databases: visits whose footprint contains P1-574 (amendment 1)
  itfx05     X05 observations in the MPC ITF within 1 deg of the path, per month (descriptive)
  skybot     SkyBoT cone searches from X05 at semi-monthly epochs
  control    Fink/LSST cone-search controls (frozen control and amendment-2 control)
  fink       Fink/LSST cone searches along the path, one per night

Propagation uses the identity pre-check's unmodified copies of orbit.py and frozen.py.
Usage: python rubin.py STEP --kernel de440s.bsp [--work DIR] [--itf itf.txt.gz]
"""
import argparse
import json
import sqlite3
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import EarthLocation, get_sun
from astropy.time import Time
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
CFG = json.loads((STUDY / "config/config.json").read_text())
sys.path.insert(0, str(REPO / CFG["precheck_code"]))
import precheck  # noqa: E402  (identity pre-check helpers; imports the unmodified frozen.py)
from precheck import frozen, ellipse_ok, offset_en, rate_ok  # noqa: E402

frozen.SITES["rubin"] = EarthLocation.from_geodetic(-70.7494 * u.deg, -30.2444 * u.deg, 2650 * u.m)
OUT = STUDY / "results"
FINK = CFG["fink_api"]
EXPECTED = {"r": 24.3, "g": 25.2, "i": 24.0, "z": 23.8}  # amendment 1 (assumed colours)

DP1 = {"47 Tuc": (6.02, -72.08), "Low Ecliptic Latitude Field": (37.86, 6.98), "Fornax dSph": (40.00, -34.45),
       "ECDFS": (53.13, -28.10), "EDFS": (59.10, -48.73), "Low Galactic Latitude Field": (95.00, -25.00),
       "Seagull": (106.23, -10.51)}
DP2 = {"Abell 2764": (5.5, -49.0), "DESI SV3 R1": (180.5, -0.3), "M49": (186.3, 6.9), "Prawn": (253.5, -41.0),
       "Trifid-Lagoon": (271.7, -23.9), "New Horizons": (289.4, -20.2), "Rubin SV 212 -7": (211.7, -7.0),
       "Rubin SV 216 -17": (216.1, -16.7), "Rubin SV 225 -40": (225.0, -39.5), "Rubin SV 280 -48": (280.1, -48.0),
       "Rubin SV 300 -41": (300.3, -41.0), "Rubin SV 320 -15": (320.2, -15.1), "DDF ELAIS S1": (9.5, -44.0),
       "DDF XMM LSS": (35.6, -4.8), "DDF ECDFS": (53.0, -28.1), "DDF EDFS a": (59.2, -49.2),
       "DDF EDFS b": (63.2, -47.8), "DDF COSMOS": (150.1, 2.1)}


def snap():
    return json.loads((REPO / CFG["orbit_snapshot"]).read_text())


def vec(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def sep_deg(ra1, dec1, ra2, dec2):
    return np.rad2deg(np.arccos(np.clip(np.sum(vec(ra1, dec1) * vec(ra2, dec2), axis=-1), -1, 1)))


def grid(kernel, t0, t1, step_days=0.25, site="geocenter"):
    """Nominal path and covariance on a regular grid (UTC MJD)."""
    t = Time(t0, scale="utc") + np.arange(0, (Time(t1) - Time(t0)).jd + step_days, step_days) * u.day
    pos, cov, _ = frozen.project(snap(), kernel, t, site, alternatives=False)
    return t.mjd, pos, cov


def interp(mjd_grid, pos, mjd):
    ra = np.rad2deg(np.interp(mjd, mjd_grid, np.unwrap(np.deg2rad(pos[:, 0])))) % 360
    return ra, np.interp(mjd, mjd_grid, pos[:, 1])


def save(name, obj):
    OUT.mkdir(exist_ok=True)
    (OUT / name).write_text(json.dumps(obj, indent=1, default=float) + "\n")


# ---------------------------------------------------------------- step 1
def cmd_fields(a):
    res = {}
    for tag, fields, key in (("DP1", DP1, "dp1_period_utc"), ("DP2", DP2, "dp2_period_utc")):
        g, pos, _ = grid(a.kernel, *CFG[key], step_days=1)
        rows = {}
        for name, (ra, dec) in fields.items():
            s = sep_deg(pos[:, 0], pos[:, 1], ra, dec)
            k = int(np.argmin(s))
            rows[name] = dict(centre=[ra, dec], min_sep_deg=float(s[k]), at_utc=Time(g[k], format="mjd").isot[:10])
        res[tag] = dict(period_utc=CFG[key], path_start=pos[0].tolist(), path_end=pos[-1].tolist(), fields=rows)
        print(tag, "path", np.round(pos[0], 2), "->", np.round(pos[-1], 2), "| nearest field",
              min(rows.items(), key=lambda kv: kv[1]["min_sep_deg"]))
    save("fields.json", res)


# ---------------------------------------------------------------- step 1b (amendment 1)
def polygon(s_region):
    toks = s_region.replace("POLYGON", " ").replace("ICRS", " ").split()
    xy = np.array([float(x) for x in toks if x.replace(".", "", 1).replace("-", "", 1).replace("e", "", 1).isdigit()])
    return xy.reshape(-1, 2)


def inside(poly, ra, dec):
    """Point-in-polygon on the tangent plane at (ra, dec); returns (inside, distance to edge in arcsec)."""
    dra = ((poly[:, 0] - ra + 180) % 360 - 180) * np.cos(np.deg2rad(dec))
    p = np.c_[dra, poly[:, 1] - dec] * 3600
    path = MPath(np.vstack([p, p[:1]]))
    ins = bool(path.contains_point((0.0, 0.0)))
    a_, b_ = p, np.roll(p, -1, axis=0)
    ab = b_ - a_
    tt = np.clip(np.einsum("ij,ij->i", -a_, ab) / np.einsum("ij,ij->i", ab, ab), 0, 1)
    d = np.min(np.hypot(*(a_ + ab * tt[:, None]).T))
    return ins, float(d)


def cmd_coverage(a):
    dbs = sorted(Path(a.work).glob("*.db"))
    g, pos, _ = grid(a.kernel, "2024-10-01", "2026-12-12", step_days=0.25)
    out = {}
    for db in dbs:
        con = sqlite3.connect(db)
        rows = con.execute("select observationId, day_obs, band, fieldRA, fieldDec, exp_midpt_mjd, "
                           "visitExposureTime, fiveSigmaDepth, s_region, img_type, science_program, "
                           "observation_reason from observations").fetchall()
        cols = ["id", "day_obs", "band", "ra", "dec", "mjd", "exptime", "m5", "s_region", "img_type",
                "program", "reason"]
        rows = [dict(zip(cols, r)) for r in rows if r[5] is not None and r[3] is not None]
        mjd = np.array([r["mjd"] for r in rows])
        ok = (mjd >= g[0]) & (mjd <= g[-1])
        pra, pdec = interp(g, pos, np.where(ok, mjd, g[0]))
        s = sep_deg(np.array([r["ra"] for r in rows]), np.array([r["dec"] for r in rows]), pra, pdec)
        near = np.flatnonzero(ok & (s < 2.2))
        hits = []
        for i in near:
            r = rows[i]
            if not r["s_region"]:
                continue
            ins, d = inside(polygon(r["s_region"]), pra[i], pdec[i])
            if ins:
                exp = EXPECTED.get(r["band"])
                hits.append(dict(id=r["id"], day_obs=r["day_obs"], utc=Time(r["mjd"], format="mjd").isot,
                                 band=r["band"], exptime=r["exptime"], m5=r["m5"], img_type=r["img_type"],
                                 program=r["program"], reason=r["reason"], edge_arcsec=d,
                                 pred=[float(pra[i]), float(pdec[i])], expected_mag=exp,
                                 deep_enough=(None if exp is None or r["m5"] is None else bool(r["m5"] >= exp))))
        mjd_ok = mjd[ok]
        out[db.name] = dict(n_visits=len(rows), first_utc=Time(mjd_ok.min(), format="mjd").isot if len(mjd_ok) else None,
                            last_utc=Time(mjd_ok.max(), format="mjd").isot if len(mjd_ok) else None,
                            n_within_2p2deg=int(len(near)), n_containing=len(hits),
                            n_deep_enough=sum(1 for h in hits if h["deep_enough"]),
                            nights=sorted({h["day_obs"] for h in hits}), visits=hits)
        print(db.name, "visits", len(rows), "near", len(near), "containing P1-574", len(hits),
              "deep enough", out[db.name]["n_deep_enough"], "nights", out[db.name]["nights"])
    save("coverage.json", out)


# ---------------------------------------------------------------- step 2
def cmd_itfx05(a):
    lo, hi = (int(x[:4]) for x in CFG["itf_window_utc"])
    keys, codes, mjd, ra, dec, lineno, space = precheck.itf_records(a.itf, lo, hi)
    codes = np.array(codes)
    g, pos, _ = grid(a.kernel, *CFG["itf_window_utc"], step_days=1)
    w = (codes == "X05") & (mjd >= g[0]) & (mjd <= g[-1])
    pra, pdec = interp(g, pos, np.where(w, mjd, g[0]))
    s = sep_deg(ra, dec, pra, pdec)
    sel = w & (s < 1.0)
    months = {}
    for m in mjd[sel]:
        k = Time(m, format="mjd").isot[:7]
        months[k] = months.get(k, 0) + 1
    res = dict(n_itf_obs_in_years=int(len(mjd)), n_x05=int(w.sum()), n_x05_within_1deg=int(sel.sum()),
               min_sep_arcsec=float(s[w].min() * 3600) if w.any() else None, by_month=dict(sorted(months.items())))
    print(res)
    save("itf_x05.json", res)


# ---------------------------------------------------------------- step 3
def epochs():
    out = []
    for t0, t1 in CFG["skybot_seasons_utc"]:
        t = Time(t0)
        while t <= Time(t1):
            y, m = int(t.isot[:4]), int(t.isot[5:7])
            for d in CFG["skybot_days"]:
                e = Time(f"{y:04d}-{m:02d}-{d:02d}T{CFG['query_hour_utc']:02d}:00:00", scale="utc")
                if Time(t0) <= e <= Time(t1) + 1 * u.day:
                    out.append(e.isot)
            t = Time(f"{y + (m == 12):04d}-{m % 12 + 1:02d}-01")
    return out


def cmd_skybot(a):
    eps = epochs()
    pos, cov, rate = precheck.predict(snap(), a.kernel, eps, "rubin")
    recs = []

    def one(k):
        q = {"-ep": Time(eps[k], scale="utc").jd, "-ra": pos[k, 0], "-dec": pos[k, 1], "-rd": CFG["skybot_radius_deg"],
             "-mime": "text", "-output": "all", "-loc": "X05", "-filter": "0", "-objFilter": "111",
             "-from": "rubincheck"}
        r = precheck.get(precheck.SKYBOT, q)
        objs = []
        for line in (r.get("text") or "").splitlines():
            if line.startswith("#") or "|" not in line:
                continue
            f = [x.strip() for x in line.split("|")]
            try:
                ra, dec = precheck.parse_sexa(f[2], f[3])
                d = offset_en(ra, dec, *pos[k])
                rr = np.array([float(f[8]), float(f[9])])
            except (IndexError, ValueError):
                continue
            ie, _ = ellipse_ok(d, cov[k], CFG["skybot_widening_arcsec"])
            ro, ri = rate_ok(rr, rate[k], frac=CFG["rate_tolerance_fraction"], pa_tol=CFG["pa_tolerance_deg"])
            objs.append(dict(name=f[1], num=f[0], cls=f[4], vmag=f[5], sep_arcsec=float(np.hypot(*d)),
                             in_ellipse=ie, rate_ok=ro, rate_info=ri, match=bool(ie and ro)))
        ok = r.get("http") in (200, 204) and ("text" in r)
        return dict(utc=eps[k], pred=pos[k].tolist(), http=r.get("http"), error=r.get("error"),
                    checked=bool(ok), n=len(objs), matches=[o for o in objs if o["match"]],
                    nearest=min(objs, key=lambda o: o["sep_arcsec"]) if objs else None)

    with ThreadPoolExecutor(4) as pool:
        recs = list(pool.map(one, range(len(eps))))
    for r in recs:
        print(r["utc"][:10], r["http"], "n", r["n"], "matches", len(r["matches"]),
              "nearest", (r["nearest"] or {}).get("name"), round((r["nearest"] or {}).get("sep_arcsec", 0), 1))
    save("skybot_x05.json", dict(epochs=recs, n_epochs=len(recs), n_checked=sum(r["checked"] for r in recs),
                                 n_matches=sum(len(r["matches"]) for r in recs)))


# ---------------------------------------------------------------- step 4
def fink(endpoint, payload, tries=4):
    last = None
    for k in range(tries):
        try:
            r = requests.post(f"{FINK}/{endpoint}", json=payload, timeout=(15, 180))
            last = dict(http=r.status_code)
            if r.status_code == 200:
                return dict(http=200, data=r.json())
            last["text"] = r.text[:300]
        except (requests.RequestException, ValueError) as error:
            last = dict(error=type(error).__name__)
        time.sleep(3 * 2 ** k)
    return last


def cmd_control(a):
    res = {}
    gg = fink("sso", {"n_or_d": "225088", "columns": "r:midpointMjdTai,r:ra,r:dec,r:diaObjectId,r:ssObjectId"})
    first = sorted(gg["data"], key=lambda r: r["r:midpointMjdTai"])[0]
    m = first["r:midpointMjdTai"]
    cs = fink("conesearch", {"ra": first["r:ra"], "dec": first["r:dec"], "radius": 10,
                             "startdate": str(np.floor(m - 0.5) + 0.5), "window": 1.0})
    res["frozen_control_gonggong"] = dict(alert=first, conesearch_http=cs.get("http"),
                                          n_returned=len(cs.get("data") or []), passed=bool(cs.get("data")))
    ex = fink("explore", {"class": "TNS/SN Ia", "columns": "r:diaObjectId,r:ra,r:dec,r:midpointMjdTai"})
    obj = ex["data"][0]
    src = fink("sources", {"diaObjectId": str(obj["r:diaObjectId"]), "columns": "r:midpointMjdTai,r:ra,r:dec"})
    m0 = min(r["r:midpointMjdTai"] for r in src["data"])
    cs2 = fink("conesearch", {"ra": obj["r:ra"], "dec": obj["r:dec"], "radius": 10,
                              "startdate": str(np.floor(m0 - 0.5) + 0.5), "window": 1.0})
    ids = {str(r.get("i:diaObjectId", r.get("r:diaObjectId"))) for r in (cs2.get("data") or [])}
    res["amendment2_control_sn"] = dict(object=obj, first_detection_mjd=m0, conesearch_http=cs2.get("http"),
                                        n_returned=len(cs2.get("data") or []),
                                        columns=sorted((cs2.get("data") or [{}])[0].keys())[:200],
                                        passed=str(obj["r:diaObjectId"]) in ids)
    # amendment 3: date-free cone search must return a single-detection diaObject with its time
    cs3 = fink("conesearch", {"ra": 151.5937423968, "dec": 1.1583, "radius": 10})
    rec = [r for r in (cs3.get("data") or []) if str(r.get("r:diaObjectId")) == "170050503475462838"]
    res["amendment3_control_single"] = dict(diaObjectId="170050503475462838", expected_mjd_tai=61095.1636475177,
                                            conesearch_http=cs3.get("http"), n_returned=len(cs3.get("data") or []),
                                            found_mjd=[r.get("r:midpointMjdTai") for r in rec],
                                            passed=bool(rec) and abs(rec[0]["r:midpointMjdTai"] - 61095.1636475177) < 1e-6)
    print(json.dumps({k: {kk: v[kk] for kk in ("passed", "n_returned")} for k, v in res.items()}))
    save("fink_control.json", res)


def cmd_fink(a):
    n0, n1 = CFG["fink_nights_utc"]
    nights = Time(n0) + np.arange(0, (Time(n1) - Time(n0)).jd + 1) * u.day
    t04 = nights + CFG["query_hour_utc"] * u.hour
    pos, cov, rate = precheck.predict(snap(), a.kernel, t04.isot, "rubin")
    sun = get_sun(t04)
    elong = sep_deg(pos[:, 0], pos[:, 1], sun.ra.deg, sun.dec.deg)
    todo = np.flatnonzero(elong >= CFG["min_solar_elongation_deg"])
    g, gpos, gcov = grid(a.kernel, n0, Time(n1) + 2 * u.day, step_days=0.25, site="rubin")

    def one(k):
        semi = ellipse_ok(np.zeros(2), cov[k], 0)[1]
        radius = CFG["fink_radius_base_arcsec"] + max(semi)
        # amendment 3: no time filter; keep records detected within +-0.6 d of 04:00 UTC
        r = fink("conesearch", {"ra": pos[k, 0], "dec": pos[k, 1], "radius": radius})
        data = r.get("data") or []
        tmid = t04[k].mjd
        alerts = []
        for x in data:
            times = [x.get("r:midpointMjdTai"), x.get("f:firstDiaSourceMjdTaiFink")]
            times = [t for t in times if t is not None and abs(t - tmid) <= 0.6]
            if not times:
                continue
            m = times[0]
            ra = x.get("r:ra")
            dec = x.get("r:dec")
            if m is None or ra is None:
                continue
            p_ra, p_dec = interp(g, gpos, m)
            j = int(np.clip(np.searchsorted(g, m), 0, len(g) - 1))
            d = offset_en(ra, dec, p_ra, p_dec)
            ie, _ = ellipse_ok(d, gcov[j], CFG["fink_widening_arcsec"])
            alerts.append(dict(diaObjectId=str(x.get("r:diaObjectId")), mjd_tai=m,
                               ra=ra, dec=dec, band=x.get("r:band"), psfFlux=x.get("r:psfFlux"),
                               nDiaSources=x.get("r:nDiaSources"), extendedness=x.get("r:extendedness"),
                               sep_arcsec=float(np.hypot(*d)), candidate=bool(ie)))
        return dict(night=nights[k].isot[:10], elong_deg=float(elong[k]), radius_arcsec=float(radius),
                    http=r.get("http"), error=r.get("error"),
                    checked=r.get("http") == 200 and len(data) < 100, n_returned=len(data),
                    n_alerts=len(alerts), candidates=[x for x in alerts if x["candidate"]],
                    nearest=min(alerts, key=lambda x: x["sep_arcsec"]) if alerts else None)

    with ThreadPoolExecutor(4) as pool:
        recs = list(pool.map(one, todo))
    nchk = sum(r["checked"] for r in recs)
    ncand = sum(len(r["candidates"]) for r in recs)
    print("nights queried", len(recs), "checked", nchk, "with alerts", sum(r["n_alerts"] > 0 for r in recs),
          "candidates", ncand)
    save("fink_nights.json", dict(n_nights=len(recs), n_checked=nchk, n_candidates=ncand,
                                  failed=[r["night"] for r in recs if not r["checked"]], nights=recs))


def cmd_density(a):
    """Post-hoc, descriptive: are there any Fink/LSST alerts at all near P1-574's sky region?
    Date-free 1-degree cone searches on a fixed list of points (added after step 4c, see REPORT)."""
    pts = [(0, 0), (350, 0), (0, 5), (0, -10), (5, 0), (5, 5), (8, 2), (10, 0), (10, 5), (14, 6), (15, -5),
           (15, 0), (15, 3), (15.4, 7), (16, 7), (17, 7.5), (18, 8), (20, 7), (25, 10), (30, 7), (40, 10)]
    out = []
    for ra, dec in pts:
        r = fink("conesearch", {"ra": ra, "dec": dec, "radius": 3600})
        data = r.get("data") or []
        t = sorted(x["r:midpointMjdTai"] for x in data if x.get("r:midpointMjdTai") is not None)
        out.append(dict(ra=ra, dec=dec, radius_arcsec=3600, http=r.get("http"), n_returned=len(data),
                        mjd_tai_range=[t[0], t[-1]] if t else None))
        print(ra, dec, r.get("http"), len(data))
    save("fink_density_posthoc.json", dict(note="post-hoc descriptive check, not a test", points=out))


def cmd_depth(a):
    """Post-hoc, descriptive: single-visit 5-sigma depth of pre-LSST LSSTCam science visits
    (prelsst_20260619_visits.db), per band, and the fraction deeper than P1-574's expected magnitude."""
    import sqlite3
    con = sqlite3.connect(a.work / "prelsst_20260619_visits.db")
    rows = con.execute("select band, visitExposureTime, fiveSigmaDepth, observationStartMJD from observations "
                       "where img_type='science' and fiveSigmaDepth is not null").fetchall()
    expm = dict(g=25.2, r=24.3, i=24.0, z=23.8)
    out = {}
    for b, m in expm.items():
        for label, t0 in (("all", 0), ("2026", Time("2026-01-01").mjd)):
            d = np.array([r[2] for r in rows if r[0] == b and 25 <= (r[1] or 0) <= 35 and r[3] >= t0])
            if len(d) == 0:
                continue
            out[f"{b}_{label}"] = dict(n=int(len(d)), expected_mag=m,
                                       p10_p50_p90=[float(x) for x in np.percentile(d, [10, 50, 90])],
                                       frac_deeper=float(np.mean(d >= m)),
                                       frac_deeper_by_0p5=float(np.mean(d >= m + 0.5)))
            print(b, label, out[f"{b}_{label}"])
    save("depth_posthoc.json", dict(note="post-hoc descriptive, 25-35 s science visits", bands=out))


def cmd_ma127(a):
    """Post-hoc: the step-3 formal match 2025 MA127. Fetch its JPL SBDB orbit and MPC observations."""
    sb = requests.get("https://ssd-api.jpl.nasa.gov/sbdb.api", params={"sstr": "2025 MA127"}, timeout=60).json()
    el = {e["name"]: e["value"] for e in sb["orbit"]["elements"]}
    obs = requests.get("https://data.minorplanetcenter.net/api/get-obs",
                       json={"desigs": ["2025 MA127"], "output_format": ["OBS80"]}, timeout=60).json()
    lines = [l for l in obs[0]["OBS80"].splitlines() if l.strip()]
    stations = sorted({l[77:80] for l in lines})
    out = dict(orbit_class=sb["object"]["orbit_class"], a_au=el["a"], e=el["e"], i_deg=el["i"],
               first_obs=sb["orbit"]["first_obs"], last_obs=sb["orbit"]["last_obs"],
               condition_code=sb["orbit"]["condition_code"], n_obs=len(lines), stations=stations,
               first_line=lines[0], last_line=lines[-1], obs80=lines)
    print({k: v for k, v in out.items() if k != "obs80"})
    save("ma127_posthoc.json", out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["fields", "coverage", "itfx05", "skybot", "control", "fink", "density", "depth", "ma127"])
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--work", type=Path, default=Path("/tmp/euclid-ees-tno-work/rubin"))
    p.add_argument("--itf", type=Path, default=Path("/tmp/euclid-ees-tno-work/itf/itf.txt.gz"))
    a = p.parse_args()
    globals()["cmd_" + a.step](a)


if __name__ == "__main__":
    main()
