"""P1-574 identity pre-check (study 2026-12-11-p1574-identity-precheck).

Steps (run in order):
  sanity   reproduce archived frozen predictions with the copied propagator
  sbident  query JPL sb_ident and SkyBoT at the configured epochs
  itf      compare the MPC Isolated Tracklet File against the predicted path

orbit.py and frozen.py are unmodified copies of
archive/euclid-ees/subaru/code/orbit.py and archive/euclid-ees/subaru/validation/code/frozen.py.
"""
import argparse
import csv
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import frozen  # noqa: E402  (unmodified copy)

REPO = HERE.parents[2]
STUDY = HERE.parent
CONFIG = json.loads((STUDY / "config/config.json").read_text())
frozen.SITES["geocenter"] = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)
CODE_SITE = {"568": "subaru", "W84": "decam", "500": "geocenter"}
SKYBOT = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
SBIDENT = "https://ssd-api.jpl.nasa.gov/sb_ident.api"


def snapshot():
    return json.loads((REPO / CONFIG["ephemeris"]["orbit_snapshot"]).read_text())


def predict(snap, kernel, utcs, site, alternatives=False):
    """Position, 2x2 covariance (arcsec^2, east/north) and rate ("/h, east/north)."""
    t = Time(list(utcs), scale="utc")
    pos, cov, _ = frozen.project(snap, kernel, t, site, alternatives=alternatives)
    pos2, _, _ = frozen.project(snap, kernel, t + 1 * u.hour, site, alternatives=False)
    rate = (pos2 - pos) * np.stack([np.cos(np.deg2rad(pos[:, 1])), np.ones(len(pos))], axis=1) * 3600
    return pos, cov, rate


def ellipse_ok(d_en, cov, extra):
    """True if offset (east, north arcsec) lies in the 3.44-sigma operational ellipse widened by extra."""
    floor = frozen.SITE_FLOOR ** 2
    val, vec = np.linalg.eigh(cov + np.eye(2) * floor)
    proj = vec.T @ d_en
    semi = frozen.ELLIPSE * np.sqrt(val) + extra
    return float(np.sum((proj / semi) ** 2)) <= 1.0, semi.tolist()


def offset_en(ra, dec, ra0, dec0):
    return np.array([((ra - ra0 + 180) % 360 - 180) * np.cos(np.deg2rad(dec0)) * 3600, (dec - dec0) * 3600])


def rate_ok(rate, ref, frac=None, abs_tol=None, pa_tol=20.0):
    r, r0 = np.hypot(*rate), np.hypot(*ref)
    pa = np.rad2deg(np.arctan2(rate[0], rate[1])) % 360
    pa0 = np.rad2deg(np.arctan2(ref[0], ref[1])) % 360
    dpa = abs((pa - pa0 + 180) % 360 - 180)
    ok_r = abs(r - r0) <= (frac * r0 if frac is not None else abs_tol)
    return bool(ok_r and dpa <= pa_tol), dict(rate=r, rate_ref=r0, pa=pa, pa_ref=pa0, dpa=dpa)


def cmd_sanity(a):
    snap = snapshot()
    rows = []
    ref = json.loads((REPO / "archive/euclid-ees/subaru/validation/results/refit.json").read_text())
    hold = [o for o in ref["observations"] if o["utc"] == "2020-10-14T11:37:20.792"][0]
    checks = [("subaru", hold["utc"], hold["frozen_prediction"])]
    with open(REPO / "archive/euclid-ees/subaru/validation/results/frozen_ephemerides.csv") as f:
        for r in csv.DictReader(f):
            if r["site"] == "decam" and r["utc"][:10] in ("2024-01-01", "2025-12-31"):
                checks.append(("decam", r["utc"], [float(r["ra_deg"]), float(r["dec_deg"])]))
    for site, utc, archived in checks:
        pos, cov, rate = predict(snap, a.kernel, [utc], site)
        d = offset_en(pos[0, 0], pos[0, 1], *archived)
        rows.append(dict(site=site, utc=utc, archived=archived, reproduced=pos[0].tolist(),
                         diff_arcsec=float(np.hypot(*d))))
    tol = CONFIG["ephemeris"]["sanity_check"]["tolerance_arcsec"]
    out = dict(tolerance_arcsec=tol, rows=rows, passed=all(r["diff_arcsec"] <= tol for r in rows))
    (a.out / "sanity.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    if not out["passed"]:
        sys.exit("Propagator check failed: stop (protocol Method 1).")


def get(url, params, tries=4):
    last = None
    for k in range(tries):
        try:
            resp = requests.get(url, params=params, timeout=(15, 300))
            last = dict(http=resp.status_code, text=resp.text)
            if resp.status_code == 200:
                return last
        except requests.RequestException as error:
            last = dict(error=type(error).__name__)
        time.sleep(5 * 2 ** k)
    return last


def parse_sexa(ra, dec):
    c = SkyCoord(ra, dec.replace("'", " ").replace('"', ""), unit=(u.hourangle, u.deg))
    return c.ra.deg, c.dec.deg


def cmd_sbident(a):
    snap = snapshot()
    match = CONFIG["match"]
    hw = CONFIG["field_half_width_deg"]
    out = []
    # Service control: archived 2020-10-14 field, where known asteroids were previously returned.
    epochs = [dict(label="CONTROL archived 2020-10-14 field", utc="2020-10-14T11:37:20",
                   mpc_code="568", control=True)] + CONFIG["sb_ident_epochs"]
    # One integration per site (re-integrating per epoch was too slow).
    pred = {}
    for site in sorted(set(CODE_SITE[e["mpc_code"]] for e in epochs)):
        group = [e for e in epochs if CODE_SITE[e["mpc_code"]] == site]
        P, Cv, R = predict(snap, a.kernel, [e["utc"] for e in group], site)
        for e, p_, c_, r_ in zip(group, P, Cv, R):
            pred[e["label"]] = (p_, c_, r_)
    print("predictions done", flush=True)
    from concurrent.futures import ThreadPoolExecutor
    partial = a.out / "sbident_skybot.partial.json"

    def one(ep):
        p_, c_, r_ = pred[ep["label"]]
        pos, cov, rate = p_[None], c_[None], r_[None]
        ra0, dec0 = pos[0]
        c = SkyCoord(ra0 * u.deg, dec0 * u.deg)
        rec = dict(epoch=ep, predicted_radec_deg=[ra0, dec0], predicted_rate_en=rate[0].tolist(),
                   predicted_cov_en_arcsec2=cov[0].tolist())
        q = {"mpc-code": ep["mpc_code"], "obs-time": ep["utc"].replace("T", "_"),
             "fov-ra-center": c.ra.to_string(unit=u.hourangle, sep="-", precision=2, pad=True),
             "fov-dec-center": c.dec.to_string(unit=u.deg, sep="-", precision=1, pad=True, alwayssign=False),
             "fov-ra-hwidth": hw, "fov-dec-hwidth": hw, "two-pass": "true",
             "suppress-first-pass": "true", "mag-required": "false", "req-elem": "false",
             "vmag-lim": 27, "sb-kind": "a"}
        if q["fov-dec-center"].startswith("+"):
            q["fov-dec-center"] = q["fov-dec-center"][1:]
        jr = get(SBIDENT, q)
        rec["sb_ident"] = dict(params=q, http=jr.get("http"), error=jr.get("error"))
        objs = []
        try:
            body = json.loads(jr["text"])
            rec["sb_ident"]["n_second_pass"] = body.get("n_second_pass")
            rec["sb_ident"]["raw"] = body
            for row in body.get("data_second_pass", []):
                ra, dec = parse_sexa(row[1], row[2])
                d = offset_en(ra, dec, ra0, dec0)
                r = np.array([float(row[7]), float(row[8])])
                in_ell, semi = ellipse_ok(d, cov[0], match["position_extra_arcsec"])
                r_ok, rinfo = rate_ok(r, rate[0], frac=match["rate_fraction_tolerance"],
                                      pa_tol=match["pa_tolerance_deg"])
                objs.append(dict(name=row[0], offset_en_arcsec=d.tolist(), sep_arcsec=float(np.hypot(*d)),
                                 vmag=row[6], rate_en=r.tolist(), in_ellipse=in_ell, ellipse_semi=semi,
                                 rate_ok=r_ok, rate_info=rinfo, match=bool(in_ell and r_ok)))
        except (KeyError, TypeError, ValueError) as error:
            rec["sb_ident"]["parse_error"] = repr(error)
        rec["sb_ident"]["objects"] = objs
        sq = {"-ep": Time(ep["utc"], scale="utc").jd, "-ra": ra0, "-dec": dec0,
              "-rd": CONFIG["skybot_radius_deg"], "-mime": "text", "-output": "all",
              "-loc": ep["mpc_code"], "-filter": "0", "-objFilter": "111", "-from": "precheck"}
        sr = get(SKYBOT, sq)
        rec["skybot"] = dict(params=sq, http=sr.get("http"), error=sr.get("error"), text=sr.get("text"))
        sobjs = []
        for line in (sr.get("text") or "").splitlines():
            if line.startswith("#") or "|" not in line:
                continue
            f = [x.strip() for x in line.split("|")]
            try:
                ra, dec = parse_sexa(f[2], f[3])
                d = offset_en(ra, dec, ra0, dec0)
                r = np.array([float(f[8]), float(f[9])])
            except (IndexError, ValueError):
                continue
            in_ell, semi = ellipse_ok(d, cov[0], match["position_extra_arcsec"])
            r_ok, rinfo = rate_ok(r, rate[0], frac=match["rate_fraction_tolerance"],
                                  pa_tol=match["pa_tolerance_deg"])
            sobjs.append(dict(num=f[0], name=f[1], cls=f[4], vmag=f[5], dh_au=f[11],
                              offset_en_arcsec=d.tolist(), sep_arcsec=float(np.hypot(*d)),
                              rate_en=r.tolist(), in_ellipse=in_ell, rate_ok=r_ok, rate_info=rinfo,
                              match=bool(in_ell and r_ok)))
        rec["skybot"]["objects"] = sobjs
        print(ep["label"], "sb_ident http", jr.get("http"), "n", len(objs), "| skybot http", sr.get("http"),
              "n", len(sobjs), "| matches", sum(o["match"] for o in objs), sum(o["match"] for o in sobjs))
        return rec

    with ThreadPoolExecutor(4) as pool:
        futures = [pool.submit(one, ep) for ep in epochs]
        for f in futures:
            out.append(f.result())
            partial.write_text(json.dumps(out, indent=2) + "\n")
    (a.out / "sbident_skybot.json").write_text(json.dumps(out, indent=2) + "\n")


def itf_records(path, t_lo, t_hi):
    """Parse 80-column MPC lines into arrays. Second lines of satellite/roving/radar obs
    (note2 lower-case s, r, v) are skipped; first lines of space-based obs (note2 'S') are kept
    and flagged."""
    from datetime import date
    keys, codes, mjds, ras, decs, lines, space = [], [], [], [], [], [], []
    mjd_epoch = date(1858, 11, 17).toordinal()
    with gzip.open(path, "rt", errors="replace") as f:
        for n, line in enumerate(f):
            if len(line) < 80 or line[14] in "srv":
                continue
            try:
                y = int(line[15:19])
                if not (t_lo <= y <= t_hi):
                    continue
                m, d = int(line[20:22]), float(line[23:32])
                ra = (int(line[32:34]) + int(line[35:37]) / 60 + float(line[38:44]) / 3600) * 15
                sign = -1 if line[44] == "-" else 1
                dec = sign * (int(line[45:47]) + int(line[48:50]) / 60 + float(line[51:56]) / 3600)
            except ValueError:
                continue
            desig = line[5:12].strip()
            code = line[77:80]
            keys.append(desig if desig else f"blank:{code}:{line[15:25]}")
            codes.append(code)
            mjds.append(date(y, m, int(d)).toordinal() - mjd_epoch + (d - int(d)))
            ras.append(ra); decs.append(dec); lines.append(n); space.append(line[14] == "S")
    return keys, codes, np.array(mjds), np.array(ras), np.array(decs), lines, np.array(space)


def cmd_itf(a):
    snap = snapshot()
    cfg = CONFIG["itf"]
    lo, hi = (int(x[:4]) for x in cfg["time_range_utc"])
    days = Time(cfg["time_range_utc"][0], scale="utc") + np.arange(0, (hi - lo + 1) * 366, 1) * u.day
    days = days[days < Time(cfg["time_range_utc"][1], scale="utc") + 1 * u.day]
    pos, _, _ = frozen.project(snap, a.kernel, days, "geocenter", alternatives=False)
    mjd0 = days.mjd
    keys, codes, mjd, ra, dec, lineno, space = itf_records(a.itf, lo, hi)
    n_total = len(mjd)
    w = (mjd >= mjd0[0]) & (mjd <= mjd0[-1])
    p_ra = np.rad2deg(np.interp(mjd, mjd0, np.unwrap(np.deg2rad(pos[:, 0])))) % 360
    p_dec = np.interp(mjd, mjd0, pos[:, 1])
    from orbit import vector
    cosang = np.sum(vector(ra, dec) * vector(p_ra, p_dec), axis=-1)
    sep_deg = np.rad2deg(np.arccos(np.clip(cosang, -1, 1)))
    idx = np.flatnonzero(w & (sep_deg < 1.0))
    print("ITF obs read", n_total, "in window", int(w.sum()), "within 1 deg of path", len(idx))
    wanted = set(lineno[i] for i in idx)
    text = {}
    with gzip.open(a.itf, "rt", errors="replace") as f:
        for n, line in enumerate(f):
            if n in wanted:
                text[n] = line.rstrip("\n")
    results = []
    if len(idx):
        times = Time(mjd[idx], format="mjd", scale="utc")
        ppos, pcov, prate = predict(snap, a.kernel, times.isot, "geocenter")
        for i, p, c, rr in zip(idx, ppos, pcov, prate):
            d = offset_en(ra[i], dec[i], *p)
            in_ell, semi = ellipse_ok(d, c, cfg["position_extra_arcsec"])
            results.append(dict(key=keys[i], code=codes[i], space_based=bool(space[i]), mjd=float(mjd[i]),
                                ra=float(ra[i]), dec=float(dec[i]), line=text.get(lineno[i]),
                                pred=p.tolist(), offset_en_arcsec=d.tolist(), sep_arcsec=float(np.hypot(*d)),
                                in_ellipse=in_ell, ellipse_semi=semi, pred_rate_en=rr.tolist()))
    by_key = {}
    for r in results:
        by_key.setdefault(r["key"], []).append(r)
    tracklets = []
    for key, obs in by_key.items():
        if not any(o["in_ellipse"] for o in obs):
            continue
        obs.sort(key=lambda o: o["mjd"])
        t = dict(key=key, n_obs=len(obs), obs=obs)
        if len(obs) >= 2 and obs[-1]["mjd"] - obs[0]["mjd"] > 0:
            dt_h = (obs[-1]["mjd"] - obs[0]["mjd"]) * 24
            rate = offset_en(obs[-1]["ra"], obs[-1]["dec"], obs[0]["ra"], obs[0]["dec"]) / dt_h
            ok, info = rate_ok(rate, np.array(obs[0]["pred_rate_en"]), abs_tol=cfg["rate_tolerance_arcsec_per_hour"],
                               pa_tol=cfg["pa_tolerance_deg"])
            t.update(rate_en=rate.tolist(), rate_ok=ok, rate_info=info, match=ok)
        else:
            t.update(match=True, note="single observation: position-only match")
        tracklets.append(t)
    out = dict(itf_file=str(a.itf), n_obs_read=n_total, n_in_window=int(w.sum()), n_within_1deg=len(idx),
               n_within_1deg_by_year={str(y): int(np.sum((Time(mjd[idx], format="mjd").datetime64.astype("datetime64[Y]").astype(int) + 1970) == y)) for y in range(lo, hi + 1)} if len(idx) else {},
               nearest=sorted(results, key=lambda r: r["sep_arcsec"])[:25], tracklets_in_ellipse=tracklets,
               n_matching_tracklets=sum(t["match"] for t in tracklets))
    (a.out / "itf.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("nearest", "tracklets_in_ellipse")}, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["sanity", "sbident", "itf"])
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--out", type=Path, default=STUDY / "results")
    p.add_argument("--itf", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    {"sanity": cmd_sanity, "sbident": cmd_sbident, "itf": cmd_itf}[a.step](a)


if __name__ == "__main__":
    main()
