"""Short arc. Reuse P1-583's copy of the original P1-574 propagator."""

from base import *

sys.path.insert(0, str(root / "code"))
sys.path.insert(1, str(P / "code"))
import orbit
from orbit import *
from el import elements

solar_system_ephemeris.set(str(W / "de440s.bsp"))
ar = load(A / "data/single_phase1.json")
t = next(x for x in ar["tracks"] if x["name"] == cfg["target"])
pts = [x for x in t["points"] if x.get("used")]
p5 = next(
    x for x in load(A / "data/decam_phase2.json")["rows"] if x["name"] == cfg["target"]
)
tref = load(A / "data/decam_targets.json")["t_ref"]["P5"]


def inputs(*args):
    return (
        Time([p["jd"] for p in pts], format="jd"),
        Time(tref, format="jd"),
        *[np.array([p[k] for p in pts] + [p5[k]]) for k in ("ra", "dec")],
        np.array(
            [
                np.hypot(
                    np.hypot(0.187 / p["snr"], 0.008),
                    p["ref_rms"] / np.sqrt(max(p["nref"] - 3, 1)),
                )
                for p in pts
            ]
        ),
        np.array([p["obs"] for p in pts]),
        dict(pos_err_arcsec=p5["pos_err"], delta=p5["delta"]),
    )


def horizons(query, cache, label):
    f = fetch("hor/" + label + ".json", HORIZONS, params={"format": "json", **query})
    return list(
        csv.reader(
            load(f)["result"].split("$$SOE")[1].split("$$EOE")[0].strip().splitlines(),
            skipinitialspace=True,
        )
    )


orbit.horizons = horizons
orbit.inputs = inputs


def problem(floor=0.01):
    return model(
        "599",
        False,
        None,
        W,
        floor=floor,
        decam_floor=np.sqrt(0.2**2 - p5["pos_err"] ** 2),
        return_problem=True,
    )


state, modern, y, cov, meta, tan, los = problem()
t0 = meta["t0_tdb"]
K = 1731.45684


def physical(p):
    return np.concatenate(state(p[:5], p[5] / K))


def short(p, sd=None, S=cov):
    n = len(pts) if sd is None else len(pts) + 1
    mat = S[:n, :n].copy()
    if sd is not None:
        mat[-1, -1] = sd**2
    return solve_triangular(
        cholesky(mat, lower=True), (modern(p[:5], p[5] / K) - y)[:n], lower=True
    ).ravel()


def profile(d, rv=0, sd=None, S=cov):
    def f(x):
        return short(np.r_[x, d, rv] if d is not None else np.r_[x, rv], sd, S)

    a = least_squares(
        f,
        [0.0, 0.0, 12.0, 3.0] + ([50.0] if d is None else []),
        x_scale="jac",
        diff_step=1e-5,
    )
    p = np.r_[a.x, d, rv] if d is not None else np.r_[a.x, rv]
    return dict(
        p=p,
        chi2=a.fun @ a.fun,
        el=elements(physical(p), t0),
        errors=np.sqrt(np.linalg.inv(a.jac.T @ a.jac).diagonal()),
        p5_res=(modern(p[:5], rv / K) - y)[-1],
    )


def predict(ps, dates, site=SUBARU):
    dyn = list(prepare_dynamics(t0, dates))
    if site is not SUBARU:
        dyn[-1] = topocenter(dates, site)
    return propagate(np.array([physical(p) for p in ps]), t0, dates, dynamics=dyn)


if __name__ == "__main__":
    print(t0)
    nom = {str(sd): profile(None, sd=sd) for sd in [None, 0.2, 0.5]}
    print(nom, flush=True)
    D = np.unique(np.r_[np.arange(15.0, 151.0, 1), 41.106, nom["0.2"]["p"][4]])
    grid = []
    for d in D:
        r = profile(d)
        if r["el"][0] <= 0 or r["chi2"] > nom["None"]["chi2"] + 25:
            continue
        for rv in np.arange(-11, 11.01, 0.25):
            if abs(rv) > np.sqrt(orbit.GM * 2 / d) * K + 0.3:
                continue
            pp = r["p"].copy()
            pp[-1] = rv
            if elements(physical(pp), t0)[0] <= 0:
                continue
            z = profile(d, rv)
            if z["el"][0] > 0 and z["chi2"] <= nom["None"]["chi2"] + 25:
                grid.append(z)
    dates = Time([cfg["ref"]]) + np.arange(-2, 2) * u.day
    preds = predict([r["p"] for r in grid], dates)
    for r, pr in zip(grid, preds):
        r.update(sky=pr, rate=(pr[3] - pr[1]) * [3579, 3600] / 48)
    print(len(grid), np.min(preds[:, 2], 0), np.max(preds[:, 2], 0))
    dump(O / "family.json", dict(meta=meta, grid=grid, nominal=nom, utc=dates.isot))
    for r in grid:
        if r["p"][4] == 41.106 and not r["p"][5] % 1:
            print(r["p"][-1], r["sky"][2], r["rate"])
