"""Combine fixed-position forced photometry into per-epoch r magnitudes, colours and reduced magnitudes.

Per exposure: f = (flux - blank_median) / inject_ratio_offset;
sigma^2 = (blank_sigma / ratio)^2 + (0.921 f zp_err)^2 + (f ratio_sem / ratio)^2.
Model: f_k = F_epoch(k) * c_band(k) * g_k, with c_r = 1, c_g = 10^(-0.4 (g-r)), c_i = 10^(+0.4 (r-i)),
g_k = 10^(-0.4 (5 log10(r Delta) + beta alpha)) so F_epoch is the reduced-magnitude flux H_r (nmgy).
Colours either fitted (common to all epochs) or fixed to the prior. Geometry: two-body heliocentric propagation
of the no-DES orbit state, DE440s Earth and Sun (geocentre; topocentric parallax is negligible for distances).

usage: python3 combine.py --config config/config.json --forced results/forced_des.json results/forced_ref.json
           --state $WORK/phot/nodes_state.json --kernel de440s.bsp --out results/combined.json
"""
import argparse, json, math
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

GM_SUN = 2.9591220828559115e-04  # au^3/day^2
AUD = 173.1446326846693           # c in au/day


def geometry(state, t0_tdb, times, kernel):
    """r (au), Delta (au), alpha (deg) for each UTC time."""
    with solar_system_ephemeris.set(str(kernel)):
        t0 = Time(t0_tdb, format="jd", scale="tdb")
        sun0 = get_body_barycentric("sun", t0).xyz.to_value("au")
        dt = 1.0
        sunv = (get_body_barycentric("sun", t0 + dt * 86400 * __import__("astropy.units", fromlist=["s"]).s).xyz.to_value("au")
                - get_body_barycentric("sun", t0 - dt * 86400 * __import__("astropy.units", fromlist=["s"]).s).xyz.to_value("au")) / (2 * dt)
        h0 = np.r_[np.array(state[:3]) - sun0, np.array(state[3:]) - sunv]
        f = lambda t, y: np.r_[y[3:], -GM_SUN * y[:3] / np.linalg.norm(y[:3]) ** 3]
        out = []
        for t in times:
            jd = t.tdb.jd
            sol = solve_ivp(f, [0, jd - t0_tdb], h0, rtol=1e-11, atol=1e-13, method="DOP853")
            hel = sol.y[:3, -1]
            sun = get_body_barycentric("sun", t).xyz.to_value("au")
            earth = get_body_barycentric("earth", t).xyz.to_value("au")
            obj = hel + sun
            rho = obj - earth
            D = np.linalg.norm(rho)
            r = np.linalg.norm(hel)
            alpha = math.degrees(math.acos(np.dot(-hel, -rho) / (r * D)))
            out.append((r, D, alpha))
    return np.array(out)


NO_INJECT = False


def load(paths, exclude_flagged, qc=None):
    rows = []
    for p in paths:
        for key, v in json.loads(Path(p).read_text()).items():
            for c in v["ccds"]:
                if c.get("status") != "ok":
                    continue
                if exclude_flagged and c.get("flag_extended_neighbour"):
                    continue
                if qc is not None and qc.get(key, {}).get("exclude"):
                    continue
                ratio = 1.0 if NO_INJECT else c["inject_ratio_offset"]
                f = (c["flux"] - c["blank_median"]) / ratio
                s = math.sqrt((c["sigma"] / ratio) ** 2 + (0.921 * f * c["zp_err"]) ** 2 +
                              (f * c["inject_ratio_offset_sem"] / ratio) ** 2)
                rows.append(dict(exposure=key, epoch=v["target"]["season"], band=v["target"]["band"],
                                 utc=v["target"]["utc"].rstrip("Z"), flux=f, sigma=s, ratio=ratio,
                                 flagged=bool(c.get("flag_extended_neighbour"))))
    return rows


def fit(rows, epochs, colours=None, prior=None):
    """Weighted LSQ in flux. colours=None: fit g-r, r-i; else fixed (g-r, r-i). prior: (gr, sgr, ri, sri) penalty."""
    E = {e: i for i, e in enumerate(epochs)}
    f = np.array([r["flux"] for r in rows]); s = np.array([r["sigma"] for r in rows])
    gk = np.array([r["gfac"] for r in rows]); b = np.array([r["band"] for r in rows])
    ie = np.array([E[r["epoch"]] for r in rows])
    nE = len(epochs)

    def model(p):
        F = p[:nE]
        gr, ri = (p[nE], p[nE + 1]) if colours is None else colours
        c = np.where(b == "r", 1.0, np.where(b == "g", 10 ** (-0.4 * gr), 10 ** (0.4 * ri)))
        return F[ie] * c * gk

    def res(p):
        r = (f - model(p)) / s
        if colours is None and prior is not None:
            r = np.r_[r, (p[nE] - prior[0]) / prior[1], (p[nE + 1] - prior[2]) / prior[3]]
        return r
    p0 = np.r_[np.full(nE, np.median(f / gk)), [0.9, 0.3] if colours is None else []]
    sol = least_squares(res, p0)
    J = sol.jac
    cov = np.linalg.inv(J.T @ J)
    chi2 = float(np.sum(((f - model(sol.x)) / s) ** 2))
    out = dict(chi2=chi2, n=len(f), dof=len(f) - len(p0), epochs={})
    for e, i in E.items():
        F, sF = sol.x[i], math.sqrt(cov[i, i])
        out["epochs"][e] = dict(F_nmgy=F, sigma_nmgy=sF, snr=F / sF,
                                H_r=22.5 - 2.5 * math.log10(F) if F > 0 else None,
                                sigma_mag=1.0857 * sF / F if F > 0 else None,
                                n=int(np.sum(ie == i)))
    if colours is None:
        out["g_r"] = dict(value=sol.x[nE], sigma=math.sqrt(cov[nE, nE]))
        out["r_i"] = dict(value=sol.x[nE + 1], sigma=math.sqrt(cov[nE + 1, nE + 1]))
    else:
        out["colours_fixed"] = dict(g_r=colours[0], r_i=colours[1])
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--forced", type=Path, nargs="+", required=True)
    p.add_argument("--state", type=Path, required=True)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--qc", type=Path, default=None, help="results/qc.json (amendment 2); excluded exposures dropped")
    p.add_argument("--no-inject-correction", action="store_true", help="sensitivity: do not divide by the position-error flux loss")
    a = p.parse_args()
    global NO_INJECT
    NO_INJECT = a.no_inject_correction
    qc = json.loads(a.qc.read_text()) if a.qc else None
    cfg = json.loads(a.config.read_text())
    beta = 0.14
    st = json.loads(a.state.read_text())
    result = {}
    for variant, excl in (("all", False), ("exclude_flagged_neighbours", True)):
        rows = load(a.forced, excl, qc)
        times = Time([r["utc"] for r in rows], scale="utc")
        geo = geometry(st["state"], st["t0_tdb"], times, a.kernel)
        for r, (rh, D, al) in zip(rows, geo):
            r.update(r_au=rh, delta_au=D, alpha_deg=al,
                     gfac=10 ** (-0.4 * (5 * math.log10(rh * D) + beta * al)))
        epochs = sorted({r["epoch"] for r in rows})
        des = [e for e in epochs if e in ("2016", "2017", "2018")]
        rows_desjoint = [dict(r, epoch="DES" if r["epoch"] in des else r["epoch"]) for r in rows]
        ep_joint = sorted({r["epoch"] for r in rows_desjoint})
        v = dict(
            per_epoch_fitted_colours=fit(rows, epochs),
            per_epoch_prior_colours=fit(rows, epochs, colours=(0.9, 0.30)),
            des_joint_fitted_colours=fit(rows_desjoint, ep_joint),
            des_joint_prior_colours=fit(rows_desjoint, ep_joint, colours=(0.9, 0.30)),
            rows=rows)
        # colour-prior sensitivity: shift the fixed colours by their prior sigma
        v["prior_colour_shifts"] = {f"g-r={gr},r-i={ri}": {e: q["H_r"] for e, q in fit(rows_desjoint, ep_joint, colours=(gr, ri))["epochs"].items()}
                                    for gr in (0.8, 0.9, 1.0) for ri in (0.2, 0.3, 0.4)}
        # phase-coefficient sensitivity
        for bb in (0.09, 0.19):
            rr = [dict(r, gfac=10 ** (-0.4 * (5 * math.log10(r["r_au"] * r["delta_au"]) + bb * r["alpha_deg"]))) for r in rows_desjoint]
            v[f"beta_{bb}"] = {e: q["H_r"] for e, q in fit(rr, ep_joint)["epochs"].items()}
        result[variant] = v
    result["beta"] = beta
    result["qc_applied"] = str(a.qc) if a.qc else None
    result["inject_correction"] = not NO_INJECT
    result["note"] = "H_r is the reduced r magnitude (r = Delta = 1 au, alpha = 0) with beta = 0.14 mag/deg."
    a.out.write_text(json.dumps(result, indent=1, default=float) + "\n")
    for variant in ("all", "exclude_flagged_neighbours"):
        for k in ("per_epoch_fitted_colours", "des_joint_fitted_colours", "des_joint_prior_colours"):
            q = result[variant][k]
            print(variant, k, "chi2 %.1f/%d" % (q["chi2"], q["dof"]),
                  {e: "%.2f+-%.2f (S/N %.1f, n=%d)" % (x["H_r"] or np.nan, x["sigma_mag"] or np.nan, x["snr"], x["n"]) for e, x in q["epochs"].items()},
                  {c: "%.2f+-%.2f" % (q[c]["value"], q[c]["sigma"]) for c in ("g_r", "r_i") if c in q})


if __name__ == "__main__":
    main()
