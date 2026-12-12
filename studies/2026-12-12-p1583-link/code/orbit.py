"""Conditional bound-orbit profiles from 2023 Euclid DET and DECam astrometry."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import (
    EarthLocation,
    get_body_barycentric,
    solar_system_ephemeris,
)
from astropy.time import Time
from astropy.utils import iers
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

DATA = Path(__file__).resolve().parents[2] / "data"
C = 173.144632674
AS = 206264.806247
GM = 0.0002959122082855911  # AU^3 / d^2, from DE440
MASSES = dict(
    sun=1,
    jupiter=1 / 1047.3486,
    saturn=1 / 3497.898,
    uranus=1 / 22902.98,
    neptune=1 / 19412.24,
)
SUBARU = EarthLocation.from_geodetic(-155.4761 * u.deg, 19.8255 * u.deg, 4139 * u.m)
W84 = EarthLocation.from_geodetic(-70.8065 * u.deg, -30.1690 * u.deg, 2207 * u.m)
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
iers.conf.auto_download = False


def vector(ra, dec):
    ra, dec = np.deg2rad([ra, dec])
    return np.stack(
        [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1
    )


def sky(position):
    x, y, z = np.moveaxis(position, -1, 0)
    return np.stack(
        [np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arctan2(z, np.hypot(x, y)))],
        axis=-1,
    )


def topocenter(t, site):
    return (
        get_body_barycentric("earth", t).xyz.to_value(u.au)
        + site.get_gcrs_posvel(t)[0].xyz.to_value(u.au)
    ).T


def horizons(query, cache, label):
    path = cache / f"{label}.json"
    if not path.exists():
        r = requests.get(HORIZONS, params={"format": "json", **query}, timeout=60)
        r.raise_for_status()
        payload = r.json()
        if "$$SOE" not in payload.get("result", ""):
            raise RuntimeError(payload.get("error", "Horizons returned no ephemeris"))
        path.write_text(r.text)
    result = json.loads(path.read_text())["result"]
    return list(
        csv.reader(
            result.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines(),
            skipinitialspace=True,
        )
    )


def euclid(t, cache, target):
    rows = horizons(
        dict(
            COMMAND="'-680'",
            CENTER="'500@0'",
            EPHEM_TYPE="'VECTORS'",
            TLIST=" ".join(f"{x:.9f}" for x in t.tdb.jd),
            TIME_TYPE="'TDB'",
            REF_PLANE="'FRAME'",
            VEC_TABLE="'2'",
            VEC_CORR="'NONE'",
            CSV_FORMAT="'YES'",
            OUT_UNITS="'AU-D'",
        ),
        cache,
        f"euclid-{target}",
    )
    np.testing.assert_allclose(
        [float(row[0]) for row in rows], t.tdb.jd, atol=2e-8, rtol=0
    )
    return np.array([[float(x) for x in row[2:5]] for row in rows])


def inputs(target, use_stack, date):
    def load(name):
        return json.loads((DATA / f"{name}.json").read_text())

    single = load("single_phase1")
    t = next(r for r in single["tracks"] if r["name"] == target)
    if use_stack:
        row = np.array(t["stack_points"])
        jd, ra, dec = row.T
        sig = np.full(len(jd), 0.022)
        visit = np.arange(len(jd)).astype(str)
    else:
        obs = sorted((p for p in t["points"] if p.get("used")), key=lambda p: p["jd"])
        jd, ra, dec = (np.array([p[k] for p in obs]) for k in ("jd", "ra", "dec"))
        m = single["error_model"]
        sig = np.array(
            [
                np.sqrt(
                    (m["A1_mas"] / 1000 / p["snr"]) ** 2
                    + (m["B1_mas"] / 1000) ** 2
                    + p["ref_rms"] ** 2 / max(p["nref"] - 3, 1)
                )
                for p in obs
            ]
        )
        visit = np.array([p["obs"] for p in obs])
    peak = load("decam_pilot")["targets"][target]["peak"]
    t_e = Time(jd, format="jd", scale="utc")
    t_d = Time(date, scale="utc")
    return t_e, t_d, np.r_[ra, peak["ra"]], np.r_[dec, peak["dec"]], sig, visit, peak


def model(
    target,
    use_stack,
    date,
    cache,
    floor=0.010,
    decam_floor=0.05,
    rv_grid=None,
    return_problem=False,
):
    te, td, ra, dec, sig, visit, peak = inputs(target, use_stack, date)
    eye = np.r_[
        euclid(te, cache, f"{target}-{'stack' if use_stack else 'det'}"),
        topocenter(td, W84)[None, :],
    ]
    t0 = float(np.mean(te.tdb.jd) - 43 / C)  # barycentric reference emission epoch
    t = np.r_[te.tdb.jd, td.tdb.jd] - t0
    sun = get_body_barycentric("sun", Time(t0, format="jd", scale="tdb")).xyz.to_value(
        u.au
    )
    sun_vel = (
        get_body_barycentric(
            "sun", Time(t0 + 0.01, format="jd", scale="tdb")
        ).xyz.to_value(u.au)
        - get_body_barycentric(
            "sun", Time(t0 - 0.01, format="jd", scale="tdb")
        ).xyz.to_value(u.au)
    ) / 0.02
    los = vector(ra[0], dec[0])
    east = vector(ra[0] + 90, 0)
    north = np.cross(los, east)
    tangent = np.stack([east, north], axis=1)
    y = vector(ra, dec) @ tangent * AS
    cov = np.diag(np.r_[sig**2, peak["pos_err_arcsec"] ** 2 + decam_floor**2])
    cov[:-1, :-1] += floor**2 * (visit[:, None] == visit)
    L = cholesky(cov, lower=True)

    def state(p, vr):
        x = eye[0] + p[4] * los + p[:2] @ tangent.T * 43 / AS
        v = sun_vel + p[2:4] @ tangent.T * 43 / AS + vr * los
        return x, v

    def astrometry(p, vr):
        x, v = state(p, vr)
        h = x - sun
        a = -GM * h / np.linalg.norm(h) ** 3
        dt = t - np.linalg.norm(x - eye, axis=1) / C
        for _ in range(2):
            r = x + dt[:, None] * v + 0.5 * dt[:, None] ** 2 * a - eye
            dt = t - np.linalg.norm(r, axis=1) / C
        return r / np.linalg.norm(r, axis=1)[:, None] @ tangent * AS

    def f(p, vr):
        return solve_triangular(L, astrometry(p, vr) - y, lower=True).ravel()

    meta = dict(
        t0_tdb=t0,
        euclid=int(len(te)),
        decam_utc=td.isot,
        dof_fixed_rv=int(2 * (len(te) + 1) - 5),
        euclid_visit_floor_arcsec=floor,
        decam_extra_floor_arcsec=decam_floor,
        decam_peak=peak,
    )
    if return_problem:
        return state, astrometry, y, cov, meta, tangent, los
    initial = [0, 0, 12, 3, peak["delta"]]
    records = []
    for vr in rv_grid if rv_grid is not None else np.arange(-0.004, 0.00401, 0.00001):
        fit = least_squares(
            f,
            initial,
            args=(vr,),
            diff_step=1e-4,
            x_scale="jac",
            ftol=1e-9,
            gtol=1e-6,
            xtol=1e-9,
        )
        x, v = state(fit.x, vr)
        ainv = 2 / np.linalg.norm(x - sun) - np.sum((v - sun_vel) ** 2) / GM
        if ainv <= 0:
            continue
        cov_p = np.linalg.inv(fit.jac.T @ fit.jac)
        records.append(
            (
                vr,
                fit.x,
                cov_p,
                np.r_[x, v],
                float(fit.fun @ fit.fun),
                ainv,
                astrometry(fit.x, vr) - y,
            )
        )
    return records, state, meta


def prepare_dynamics(t0, dates, planets=True):
    """Simultaneous barycentric test particles, Sun and outer planets from DE440s."""
    end = min(dates.tdb.jd) - t0 - 1
    start = max(1.0, max(dates.tdb.jd) - t0 + 1)
    jd = np.linspace(end, start, int((start - end) / 3) + 2)
    names = list(MASSES) if planets else ["sun"]
    mass = GM * np.array([MASSES[name] for name in names])
    tgrid = Time(t0 + jd, format="jd", scale="tdb")
    spl = CubicSpline(
        jd,
        np.stack(
            [get_body_barycentric(name, tgrid).xyz.to_value(u.au).T for name in names],
            axis=1,
        ),
    )
    return end, start, mass, spl, topocenter(dates, SUBARU)


def propagate(states, t0, dates, *, planets=True, dynamics=None):
    states = np.atleast_2d(states)
    if dynamics is None:
        dynamics = prepare_dynamics(t0, dates, planets)
    end, start, mass, spl, observers = dynamics

    def derivative(t, packed):
        s = packed.reshape(-1, 6)
        r = spl(t)[None, :, :] - s[:, None, :3]
        g = np.sum(r * (mass / np.linalg.norm(r, axis=-1) ** 3)[..., None], axis=1)
        return np.c_[s[:, 3:], g].ravel()

    kwargs = dict(
        method="DOP853", rtol=2e-11, atol=2e-12, dense_output=True, max_step=30
    )
    back = solve_ivp(derivative, [0, min(end, -1.0)], states.ravel(), **kwargs)
    forward = (
        solve_ivp(derivative, [0, start], states.ravel(), **kwargs)
        if start > 1
        else None
    )
    assert back.success and (forward is None or forward.success)
    r_all = []
    for date, eye in zip(dates, observers):
        dt = date.tdb.jd - t0
        sol = back.sol if dt < 0 else forward.sol
        tau = np.linalg.norm(sol(dt).reshape(-1, 6)[:, :3] - eye, axis=1) / C
        # At the converged light time, linearize the dense solution about the median emission time.
        # Across the bound samples, differential light time is only a few hundredths of a day.
        for _ in range(3):
            mid = float(np.median(tau))
            s = sol(dt - mid).reshape(-1, 6)
            dl = mid - tau
            a = derivative(dt - mid, s.ravel()).reshape(-1, 6)[:, 3:]
            r = s[:, :3] + s[:, 3:] * dl[:, None] + a * dl[:, None] ** 2 / 2 - eye
            tau = np.linalg.norm(r, axis=1) / C
        r_all.append(sky(r))
    return np.stack(r_all, axis=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--decam", default="2023-12-31T01:33:00")
    a = parser.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    a.out.mkdir(parents=True, exist_ok=True)
    dates = Time(
        [
            "2019-10-16T11:00:00",
            *[
                f"2020-10-{day}T{hour:02d}:00:00"
                for day in (15, 16, 17, 18)
                for hour in (5, 8, 11, 14, 17, 20)
            ],
            "2021-10-16T11:00:00",
        ],
        scale="utc",
    )
    with solar_system_ephemeris.set(str(a.kernel)):
        records, state, meta = model("P1-574", False, a.decam, a.cache)
        vr, p, cov, states, chi, ainv, res = zip(*records)
        rv = np.array(vr)
        nominal = int(np.argmin(abs(rv)))
        systematic = {}
        for name, stacks, floor, d_floor, time in [
            ("stack", True, 0.0, 0.05, a.decam),
            ("larger_floors", False, 0.025, 0.12, a.decam),
            ("decam_early", False, 0.010, 0.05, "2023-12-31T01:20:00"),
            ("decam_late", False, 0.010, 0.05, "2023-12-31T01:46:00"),
        ]:
            x, st, m = model("P1-574", stacks, time, a.cache, floor, d_floor, [0.0])
            systematic[name] = dict(
                chi2=x[0][4],
                delta=x[0][1][4],
                position=propagate(x[0][3], m["t0_tdb"], dates)[0].tolist(),
                state=x[0][3].tolist(),
                t0_tdb=m["t0_tdb"],
                covariance=x[0][2].tolist(),
                fit_parameters=x[0][1].tolist(),
            )
        rng = np.random.default_rng(574)
        # Conditional astrometric uncertainty at fixed radial speed. RV nodes are
        # a profile, so the sample draws per node assign no population posterior.
        profiles = []
        for v, pp, cc in zip(rv, p, cov):
            for draw in rng.multivariate_normal(pp, cc, size=5):
                profiles.append(np.concatenate(state(draw, v)))
        tracks = propagate(np.array(states), meta["t0_tdb"], dates)
        draws = propagate(np.array(profiles), meta["t0_tdb"], dates)
        alt = propagate(states[nominal], meta["t0_tdb"], dates, planets=False)[0]
    summary = dict(
        meta,
        reference="Barycentric astrometric ICRF; distances AU; velocities AU/day",
        grid_dates_utc=dates.isot.tolist(),
        rv_au_day=list(vr),
        state=np.asarray(states).tolist(),
        chi2=list(chi),
        inv_semimajor_axis_per_au=list(ainv),
        fits=np.asarray(p).tolist(),
        residual_en_arcsec=np.asarray(res[nominal]).tolist(),
        nominal_index=nominal,
        profile_radec_deg=tracks.tolist(),
        nominal_conditional_covariance=np.asarray(cov[nominal]).tolist(),
        sky_draw_percentiles_deg=np.percentile(draws, [0.5, 50, 99.5], axis=0).tolist(),
        sensitivity=systematic,
        sun_only_radec_deg=alt.tolist(),
    )
    (a.out / "orbit.json").write_text(json.dumps(summary, separators=(",", ":")) + "\n")
    with (a.out / "ephemeris.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "utc",
                "ra_deg",
                "dec_deg",
                "profile_ra_min_deg",
                "profile_ra_max_deg",
                "profile_dec_min_deg",
                "profile_dec_max_deg",
                "sample_ra_p005_deg",
                "sample_ra_p995_deg",
                "sample_dec_p005_deg",
                "sample_dec_p995_deg",
            ]
        )
        for j, date in enumerate(dates.isot):
            w.writerow(
                [
                    date,
                    *tracks[nominal, j],
                    *np.sort(tracks[:, j, 0])[[0, -1]],
                    *np.sort(tracks[:, j, 1])[[0, -1]],
                    *np.percentile(draws[:, j, 0], [0.5, 99.5]),
                    *np.percentile(draws[:, j, 1], [0.5, 99.5]),
                ]
            )
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.1), layout="constrained")
    j = list(dates.isot).index("2020-10-16T11:00:00.000")
    ax.scatter(
        draws[:, j, 0],
        draws[:, j, 1],
        s=4,
        alpha=0.2,
        label="Conditional astrometry draws",
    )
    pts = ax.scatter(
        *tracks[:, j, :].T,
        c=rv * 1731.4568,
        s=10,
        cmap="viridis",
        label="Bound profile",
    )
    ax.scatter(
        *tracks[nominal, j], marker="+", s=85, color="black", label="Zero radial speed"
    )
    fig.colorbar(pts, ax=ax, label="Radial speed (km/s)")
    ax.set(
        xlabel="ICRF RA (deg)",
        ylabel="ICRF Dec (deg)",
        title="Subaru · 2020-10-16 11:00 UTC",
    )
    ax.invert_xaxis()
    ax.legend(loc="best", fontsize=7)
    bx.plot(rv * 1731.4568, chi)
    bx.set(
        xlabel="Radial speed (km/s)",
        ylabel="Astrometric χ²",
        title="Euclid + DECam short arc",
    )
    fig.savefig(a.out / "orbit.png", dpi=160)
    print("Bound grid", len(vr), "nominal fit", p[nominal], "chi2", chi[nominal])
    print(
        "Nominal",
        dates.isot[j],
        tracks[nominal, j],
        "range",
        tracks[:, j].min(0),
        tracks[:, j].max(0),
    )


if __name__ == "__main__":
    main()
