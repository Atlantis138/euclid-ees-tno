from start import *
from el import elements

state, modern, y, cov, m, *_ = model(
    "583",
    False,
    None,
    Path("results"),
    decam_floor=np.sqrt(0.15**2 - 0.103**2),
    return_problem=True,
)
t0 = m["t0_tdb"]
g = np.load("results/grid0.15.npz")


def fit(dates, obs, site=SUBARU, sig=0.30, start=23, ds=0.15, initial=None):
    dyn = list(prepare_dynamics(t0, dates))
    dyn[-1] = topocenter(dates, site)
    S = cov.copy()
    S[-1, -1] = ds**2
    L = cholesky(S, lower=True)

    def physical(p):
        return np.concatenate(state(p[:5], p[5] / 1731.457))

    def residual(p):
        d = propagate(physical(p), t0, dates, dynamics=dyn)[0] - obs
        d[:, 0] = (d[:, 0] + 180) % 360 - 180
        return np.r_[
            solve_triangular(L, modern(p[:5], p[5] / 1731.457) - y, lower=True).ravel(),
            (
                d
                * [3600, 3600]
                * np.c_[np.cos(np.radians(obs[:, 1])), np.ones(len(obs))]
                / sig
            ).ravel(),
        ]

    def jac(p):
        dp = np.diag([0.0002, 0.0002, 0.00002, 0.00002, 0.0001, 0.00005])
        return np.column_stack(
            [(residual(p + d) - residual(p - d)) / (2 * d.max()) for d in dp]
        )

    x0 = np.r_[g["p"][start], g["rv"][start] * 1731.457] if initial is None else initial
    f = least_squares(residual, x0, jac=jac, x_scale="jac", max_nfev=35, ftol=1e-7)
    return dict(
        chi2=f.fun @ f.fun,
        dof=len(f.fun) - 6,
        zmax=max(abs(f.fun)),
        el=list(elements(physical(f.x), t0)),
        p=f.x.tolist(),
        res=f.fun.tolist(),
        state=physical(f.x).tolist(),
        cov=np.linalg.inv(f.jac.T @ f.jac).tolist(),
    )


if __name__ == "__main__":
    out = []
    for r in json.load(open("results/itf.json")):
        if "H200024" in r["key"]:
            continue
        lines = r["lines"]
        dates = (
            Time([f"{l[15:19]}-{l[20:22]}-{l[23:25]}" for l in lines])
            + np.array([float(l[25:32]) for l in lines]) * u.day
        )
        obs = np.array(
            [
                [
                    int(l[32:34]) * 15 + float(l[35:37]) / 4 + float(l[38:44]) / 240,
                    (int(l[45:47]) + float(l[48:50]) / 60 + float(l[51:56]) / 3600)
                    * (-1 if l[44] == "-" else 1),
                ]
                for l in lines
            ]
        )
        site = (
            SUBARU
            if "T09" in r["key"]
            else EarthLocation.from_geocentric(
                *(
                    6378137
                    * np.array(
                        [
                            0.721406 * np.cos(np.deg2rad(5.71239)),
                            0.721406 * np.sin(np.deg2rad(5.71239)),
                            0.690350,
                        ]
                    )
                ),
                unit="m",
            )
        )
        for ds in [0.45] if "inflated" in __import__("sys").argv else [0.15, 1e5]:
            if ds == 0.45 and "H451856" not in r["key"]:
                continue
            try:
                z = fit(dates, obs, site, start=min(46, r["k"] // 3 * 2), ds=ds)
                print(r["key"], ds, z["chi2"], z["zmax"], z["el"][:3], flush=True)
                out.append(dict(key=r["key"], ds=ds, **z))
                json.dump(
                    out,
                    open(
                        "results/inflated.json" if ds == 0.45 else "results/joint.json",
                        "w",
                    ),
                )
            except Exception as ex:
                print(repr(ex))
