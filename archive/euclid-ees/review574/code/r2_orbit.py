"""R2 (zero-trust review of P1-574): an orbit fitter written independently of the Codex code.

* Dynamics: REBOUND IAS15, Sun + Jupiter..Neptune (states from JPL Horizons at the reference epoch, ICRF,
  barycentric), the body as a test particle. Inner planets ignored.
* Observers: barycentric position of each site from Horizons (-680 Euclid, W84 DECam/CTIO, 568 Maunakea).
* Light time iterated; positions are astrometric (ICRF) RA/Dec; no aberration terms beyond light time
  (the archives' Gaia-tied astrometry is astrometric).
* Data: our own Euclid single-exposure positions and our own 2023 DECam peak; everything else is a CLAIM taken
  from Codex's files, to be tested here for mutual consistency only (pixels are checked in R3).

usage: python3 r2_orbit.py build | fit
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
SUB = os.path.join(HERE, "..", "..", "subaru")
EE = os.path.join(HERE, "..", "..")
CACHE = os.path.join(RES, "r2_horizons_cache.json")
K2 = 0.01720209895 ** 2
GM = {10: 1.0, 5: 1 / 1047.348644, 6: 1 / 3497.9018, 7: 1 / 22902.951, 8: 1 / 19412.26}
SITE = {"euclid": "500@-680", "decam": "W84@399", "decam2023": "W84@399", "subaru": "568@399", "cfht": "568@399"}
_cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}


def hz(q):
    key = json.dumps(q, sort_keys=True)
    if key in _cache:
        return _cache[key]
    for k in range(8):
        try:
            r = json.load(urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q),
                                                 timeout=120))
            _cache[key] = r
            return r
        except Exception as ex:      # noqa: BLE001
            print("horizons retry", k, ex)
            time.sleep(3 * (k + 1))
    raise RuntimeError("horizons failed")


def save_cache():
    json.dump(_cache, open(CACHE, "w"))


def vectors(cmd, center, jds):
    """Position (AU) and velocity (AU/d) of cmd relative to center, ICRF equatorial, at TDB jds."""
    jds = list(jds)
    order = np.argsort(jds)
    srt = [jds[i] for i in order]
    res = vectors_sorted(cmd, center, srt)
    out = np.zeros_like(res)
    out[order] = res
    return out


def vectors_sorted(cmd, center, jds):
    """Horizons returns a TLIST sorted in time, so only call this with sorted times."""
    out = []
    for i in range(0, len(jds), 50):
        ch = jds[i:i + 50]
        q = dict(format="json", COMMAND=f"'{cmd}'", CENTER=f"'{center}'", EPHEM_TYPE="VECTORS", REF_PLANE="FRAME",
                 OUT_UNITS="AU-D", VEC_TABLE="2", CSV_FORMAT="YES", TLIST=" ".join(f"'{j:.9f}'" for j in ch),
                 TIME_TYPE="TDB")
        r = hz(q)["result"]
        rows = [l.split(",") for l in r.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]
        out += [[float(x) for x in row[2:8]] for row in rows]
    return np.array(out)


def tdb(utc):
    from astropy.time import Time
    return float(Time(utc, scale="utc").tdb.jd)


def cmd_build():
    obs = []
    # --- ours: Euclid single exposures
    t = [x for x in json.load(open(os.path.join(EE, "data", "single_phase1.json")))["tracks"] if x["name"] == "P1-574"][0]
    from astropy.time import Time
    for p in t["points"]:
        if p.get("status") == "ok" and p.get("used"):
            jd_utc = p["jd"]
            obs.append(dict(site="euclid", tdb=float(Time(jd_utc, format="jd", scale="utc").tdb.jd), ra=p["ra"],
                            dec=p["dec"], sig=float(np.hypot(0.03, 0.01)), src=f"ours Euclid {p['obs']}", owner="ours",
                            epoch="2023"))
    # --- ours: DECam 2023-12-31 (P5, 8 frames) peak from 26_decam.py; time = mean of the frames' mid-times
    r = json.load(open(os.path.join(EE, "pipeline", "work", "dq2", "res_P1-574.json")))
    fr = json.load(open(os.path.join(EE, "pipeline", "work", "dq", "find.json")))
    fr = fr if isinstance(fr, list) else fr.get("rows", fr)
    keys = {f["key"] for f in r["frames"]}
    mids = [x["dateobs_center"] for x in fr if os.path.basename(x.get("archive_filename", "")).split("_o")[0] in keys
            and x.get("prod_type") == "image"]
    mids = sorted(set(mids))
    assert len(mids) == len(keys), (len(mids), len(keys))
    jdm = float(np.mean([tdb(m.replace("Z", "")) for m in mids]))
    pk = r["peak"]
    obs.append(dict(site="decam2023", tdb=jdm, ra=pk["ra"], dec=pk["dec"], sig=float(np.hypot(pk["pos_err_arcsec"], 0.07)),
                    src="ours DECam 2023-12-31 stack (26_decam.py)", owner="ours", epoch="2023"))
    # --- Codex claims
    fit = json.load(open(os.path.join(SUB, "des", "results", "cfht", "fit-joint", "refit.json")))
    for o in fit["observations"]:
        ep = o["utc"][:4] if o["site"] != "subaru" else ("2020-10-14" if o["utc"].startswith("2020-10-14") else "2020")
        obs.append(dict(site=o["site"], tdb=tdb(o["utc"]), ra=float(o["ra_deg"]), dec=float(o["dec_deg"]), sig=float(o["sigma_arcsec"]),
                        src=f"Codex {o['source']}", owner="codex", epoch=ep, utc=o["utc"]))
    for o in json.load(open(os.path.join(SUB, "des", "results", "cfht", "fit-joint", "holdout.json"))):
        obs.append(dict(site=o["site"], tdb=tdb(o["utc"]), ra=float(o["ra_deg"]), dec=float(o["dec_deg"]), sig=float(o["sigma_arcsec"]),
                        src=f"Codex holdout {o['source']}", owner="codex", epoch="2003", utc=o["utc"]))
    # observer barycentric positions
    for s in sorted({o["site"] for o in obs}):
        idx = [i for i, o in enumerate(obs) if o["site"] == s]
        v = vectors("0", SITE[s], [obs[i]["tdb"] for i in idx])
        for i, row in zip(idx, v):
            obs[i]["obs_xyz"] = (-row[:3]).tolist()
    save_cache()
    json.dump(obs, open(os.path.join(RES, "r2_obs.json"), "w"), indent=1)
    print(len(obs), "observations;", {e: sum(o["epoch"] == e for o in obs) for e in sorted({o["epoch"] for o in obs})})


# ----------------------------------------------------------------------------------------------- dynamics
T0 = None
PLAN = None


def planets(t0):
    global PLAN
    if PLAN is None or PLAN[0] != t0:
        PLAN = (t0, {k: vectors(str(k), "500@0", [t0])[0] for k in GM})
    return PLAN[1]


def positions(state, t0, times):
    """Barycentric positions of the test particle at the given TDB times."""
    import rebound
    P = planets(t0)
    order = np.argsort(times)
    out = np.zeros((len(times), 3))
    for direction in (+1, -1):
        sel = [i for i in order if (times[i] - t0) * direction >= 0]
        if direction < 0:
            sel = sel[::-1]
        if not sel:
            continue
        sim = rebound.Simulation()
        sim.G = K2
        sim.integrator = "ias15"
        for k in (10, 5, 6, 7, 8):
            x = P[k]
            sim.add(m=GM[k], x=x[0], y=x[1], z=x[2], vx=x[3], vy=x[4], vz=x[5])
        sim.add(m=0, x=state[0], y=state[1], z=state[2], vx=state[3], vy=state[4], vz=state[5])
        sim.N_active = 5
        sim.t = t0
        for i in sel:
            sim.integrate(times[i], exact_finish_time=1)
            p = sim.particles[5]
            out[i] = (p.x, p.y, p.z)
    return out


def predict(state, t0, obs):
    tt = np.array([o["tdb"] for o in obs])
    O = np.array([o["obs_xyz"] for o in obs])
    te = tt.copy()
    for _ in range(3):
        X = positions(state, t0, te)
        d = np.linalg.norm(X - O, axis=1)
        te = tt - d * 0.0057755183
    g = X - O
    ra = np.degrees(np.arctan2(g[:, 1], g[:, 0])) % 360
    dec = np.degrees(np.arcsin(g[:, 2] / np.linalg.norm(g, axis=1)))
    return ra, dec, d


def resid(state, t0, obs):
    ra, dec, _ = predict(state, t0, obs)
    r = []
    for o, a, b in zip(obs, ra, dec):
        dra = ((a - o["ra"] + 180) % 360 - 180) * np.cos(np.radians(o["dec"])) * 3600
        r += [dra / o["sig"], (b - o["dec"]) * 3600 / o["sig"]]
    return np.array(r)


def initial_state(obs, t0, dist):
    """Straight guess: place the body at the 2023 direction at geocentric distance dist with zero radial
    velocity and the measured sky motion."""
    e = [o for o in obs if o["epoch"] == "2023" and o["site"] == "euclid"]
    e = sorted(e, key=lambda o: o["tdb"])
    a, b = e[0], e[-1]
    def u(o):
        ra, de = np.radians(o["ra"]), np.radians(o["dec"])
        return np.array([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])
    p0 = np.array(a["obs_xyz"]) + dist * u(a)
    p1 = np.array(b["obs_xyz"]) + dist * u(b)
    v = (p1 - p0) / (b["tdb"] - a["tdb"])
    # remove the observer's motion: crude, refined by the fit
    return np.r_[p0 + v * (t0 - a["tdb"]), v * 0 + np.cross([0, 0, 1], p0) / np.linalg.norm(p0) * np.sqrt(K2 / np.linalg.norm(p0))]


def resid_prior(x, t0, obs, prior):
    r = resid(x, t0, obs)
    if prior is None:
        return r
    rv = x[:3] @ x[3:] / np.linalg.norm(x[:3])      # barycentric radial velocity, AU/d
    return np.r_[r, rv / prior]


def fit(obs, t0, x0, prior=None):
    from scipy.optimize import least_squares
    s = least_squares(lambda x: resid_prior(x, t0, obs, prior), x0, x_scale=np.r_[np.full(3, 1e-3), np.full(3, 1e-6)],
                      method="lm", max_nfev=400)
    J = s.jac
    cov = np.linalg.pinv(J.T @ J)
    cov = (cov + cov.T) / 2
    n = 2 * len(obs)
    return s.x, cov, float(np.sum(s.fun[:n] ** 2)), n - 6


def elements(state):
    r = state[:3]; v = state[3:]
    # barycentric -> rough heliocentric elements are not needed precisely; report osculating barycentric a, e, i(ecl)
    eps = np.radians(23.4392911)
    R = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
    r, v = R @ r, R @ v
    mu = K2 * sum(GM.values())
    h = np.cross(r, v)
    a = 1 / (2 / np.linalg.norm(r) - v @ v / mu)
    ev = np.cross(v, h) / mu - r / np.linalg.norm(r)
    return dict(a_au=float(a), e=float(np.linalg.norm(ev)), i_deg=float(np.degrees(np.arccos(h[2] / np.linalg.norm(h)))))


def sky_offsets(state, t0, obs, cov=None, nsamp=300, seed=1):
    """Predicted minus claimed (E, N arcsec) for obs, with a sampled 1-sigma ellipse from cov."""
    ra, dec, d = predict(state, t0, obs)
    off = [(((a - o["ra"] + 180) % 360 - 180) * np.cos(np.radians(o["dec"])) * 3600, (b - o["dec"]) * 3600)
           for o, a, b in zip(obs, ra, dec)]
    sig = None
    if cov is not None:
        rng = np.random.default_rng(seed)
        S = rng.multivariate_normal(state, cov, nsamp)
        pr = np.array([predict(s, t0, obs)[:2] for s in S])         # nsamp, 2, nobs
        sig = []
        for j, o in enumerate(obs):
            dE = ((pr[:, 0, j] - ra[j] + 180) % 360 - 180) * np.cos(np.radians(o["dec"])) * 3600
            dN = (pr[:, 1, j] - dec[j]) * 3600
            C = np.cov(dE, dN)
            w = np.linalg.eigvalsh(C)
            sig.append(dict(major=float(np.sqrt(w[-1])), minor=float(np.sqrt(max(w[0], 0))), cov=C.tolist()))
    return off, sig, d


def chi_in(off, s, extra):
    """Mahalanobis distance of a claimed point from the prediction (prediction cov + measurement sigma)."""
    C = np.array(s["cov"]) + np.eye(2) * extra ** 2
    v = np.array(off)
    return float(np.sqrt(v @ np.linalg.solve(C, v)))


def cmd_fit():
    obs = json.load(open(os.path.join(RES, "r2_obs.json")))
    t0 = float(np.mean([o["tdb"] for o in obs if o["epoch"] == "2023"]))
    out = dict(t0_tdb=t0, tests=[])

    PRIOR = 0.0006          # 1 km/s on the barycentric radial velocity, only for the 2023-only short arc

    def run(train_eps, test_eps, label, x0, prior=None):
        tr = [o for o in obs if o["epoch"] in train_eps]
        te = [o for o in obs if o["epoch"] in test_eps]
        x, cov, c2, dof = fit(tr, t0, x0, prior)
        x, cov, c2, dof = fit(tr, t0, x, prior)
        rec = dict(label=label, train=train_eps, test=test_eps, n_train=len(tr), chi2=c2, dof=dof, prior_rv_au_d=prior,
                   elements=elements(x), dist_2023_au=float(np.linalg.norm(x[:3] - np.array(
                       [o for o in obs if o["epoch"] == "2023"][0]["obs_xyz"]))), state=x.tolist())
        rr = resid(x, t0, tr).reshape(-1, 2)
        rec["train_resid_sig"] = {e: round(float(np.sqrt(np.mean(np.sum(rr[[i for i, o in enumerate(tr) if o["epoch"] == e]] ** 2, 1)))), 2)
                                  for e in train_eps}
        if te:
            off, sig, _ = sky_offsets(x, t0, te, cov)
            rec["predictions"] = [dict(epoch=o["epoch"], src=o["src"], tdb=o["tdb"], pred_minus_claim_EN=[round(q[0], 3), round(q[1], 3)],
                                       sep=round(float(np.hypot(*q)), 3), pred_sigma_major=round(s["major"], 3),
                                       pred_sigma_minor=round(s["minor"], 3), mahal=round(chi_in(q, s, o["sig"]), 2))
                                  for o, q, s in zip(te, off, sig)]
        out["tests"].append(rec)
        print(f"\n== {label}: chi2 {c2:.1f}/{dof}  a={rec['elements']['a_au']:.3f} e={rec['elements']['e']:.4f} "
              f"i={rec['elements']['i_deg']:.3f}  D2023={rec['dist_2023_au']:.2f}  rms/sig by epoch {rec['train_resid_sig']}")
        for p in rec.get("predictions", []):
            print(f"   {p['epoch']:>10} {p['src'][:34]:34} sep {p['sep']:10.3f}\"  pred 1sig {p['pred_sigma_major']:9.3f} x "
                  f"{p['pred_sigma_minor']:7.3f}\"  mahal {p['mahal']:7.2f}")
        return x
    all_eps = ["2003", "2004", "2016", "2017", "2018", "2020", "2020-10-14", "2023"]
    # incremental starting solutions (only to find the minimum; each test below refits from scratch-ish)
    best = None
    for d in (35, 40, 43, 46, 50):
        x, cov, c2, dof = fit([o for o in obs if o["epoch"] == "2023"], t0, initial_state(obs, t0, d), PRIOR)
        x, cov, c2, dof = fit([o for o in obs if o["epoch"] == "2023"], t0, x, PRIOR)
        if best is None or c2 < best[1]:
            best = (x, c2)
    x23 = best[0]
    x23 = run(["2023"], ["2020", "2020-10-14", "2016", "2018", "2017", "2004", "2003"], "2023 only (Euclid+DECam, ours; rv prior 1 km/s)", x23, PRIOR)
    x20 = run(["2023", "2020"], ["2020-10-14", "2016", "2017", "2018", "2004", "2003"], "2020 (3 nights) + 2023 -> others", x23)
    x20b = run(["2023", "2020", "2020-10-14"], ["2016", "2017", "2018", "2004", "2003"], "2020 (4 nights) + 2023 -> others", x20)
    x16 = run(["2023", "2020", "2020-10-14", "2016"], ["2018", "2017", "2004", "2003"], "+2016 -> 2018 and older", x20b)
    x18 = run(["2023", "2020", "2020-10-14", "2018"], ["2016", "2017", "2004", "2003"], "+2018 (not 2016) -> 2016 and older", x20b)
    xd = run(["2023", "2020", "2020-10-14", "2016", "2018"], ["2017", "2004", "2003"], "+DES -> CFHT", x16)
    x17 = run(["2023", "2020", "2020-10-14", "2016", "2018", "2017"], ["2004", "2003"], "+2017 -> 2004/2003", xd)
    xa = run([e for e in all_eps if e != "2003"], ["2003"], "all claims except 2003 -> 2003 (Codex's holdout)", x17)
    for e in ["2004", "2016", "2017", "2018", "2020", "2020-10-14"]:
        run([x for x in all_eps if x not in (e, "2003")], [e], f"leave out {e}", xa)
    save_cache()
    json.dump(out, open(os.path.join(RES, "r2_orbit.json"), "w"), indent=1)


if __name__ == "__main__":
    {"build": cmd_build, "fit": cmd_fit}[sys.argv[1]]()
