"""Local profile fit at the individual DECam exposure times, never converting a group into a position."""

from forced import *
from scipy.ndimage import spline_filter
from scipy.optimize import minimize
from scipy.linalg import solve_triangular
from consensus import stack
from offsetfit import full_elements


def interpolator(planes):
    # Cardinal cubic B-splines. Do not mix neighbouring images.
    a = np.array([spline_filter(np.nan_to_num(m, nan=0.0), order=3) for m in planes])

    def sample(d):
        ii = np.arange(len(a))
        return at(a, [ii, 18 + d[:, 1] * 4, 18 - d[:, 0] * 4], order=3, prefilter=False)

    # scipy interpolates across the first dimension too. Prefilter all three axes.
    if len(planes) > 1:
        a = spline_filter(np.nan_to_num(planes, nan=0.0), order=3)
    np.testing.assert_allclose(
        sample(np.zeros((len(a), 2))), planes[:, 18, 18], atol=2e-6
    )
    return sample


def controls():
    r = load(R / "dec_ctrl.json")
    st = np.stack([np.load(W / "meas" / f"{q['expnum']}.npz")["diff_stamp"] for q in r])
    fn = interpolator(st)

    def peak(f):
        fit = minimize(
            lambda a: -np.mean(f(np.tile(a, (len(st), 1)))), [0.0, 0.0], method="BFGS"
        )
        return dict(offset=fit.x, score=-fit.fun)

    real = peak(fn)
    inj = []
    for x, y in [[0.35, -0.25], [-0.25, 0.45], [0, 0]]:
        arr = np.array(
            [6 * np.exp(-0.5 * ((-X * 0.25 - x) ** 2 + (Y * 0.25 - y) ** 2) / 0.7**2)]
            * len(st)
        )
        q = peak(interpolator(arr))
        q.update(expected=[x, y], error=np.linalg.norm(q["offset"] - [x, y]))
        inj.append(q)
    print(real, inj, flush=True)
    assert np.linalg.norm(real["offset"]) < 0.6 and max(q["error"] for q in inj) < 0.01
    save("interp_control", dict(real=real, injected=inj))


def getrows():
    ex = load(R / "stats_prior.json")["expnum"]
    rows = [
        r
        for r in load(R / "dec_prior.json")
        if r["expnum"] in ex and r["source"] != "late"
    ]
    assert len(rows) == 121
    return rows


def hsc():
    rows = list(csv.DictReader((old / "results/residuals2017.csv").open()))[:3]
    return [
        (
            track(Time([r["time_utc"]])),
            np.array([[float(r["ra_deg"]), float(r["dec_deg"])]]),
        )
        for r in rows
    ]


def deriv(f):
    delta = np.diag([2e-5, 2e-5, 2e-6, 2e-6, 1.0e-5, 1.0e-5])
    return np.stack([(f(p0 + d) - f(p0 - d)) / (2 * d.max()) for d in delta], axis=-1)


def design():
    hs = hsc()

    def asta(p):
        return np.r_[
            short(p), np.concatenate([residual(f(p), z).ravel() / 0.08 for f, z in hs])
        ]

    rows = getrows()
    cc = np.array([r["pred"][0] for r in rows])
    fns = [track(Time([r["mid"]], format="mjd"), W84) for r in rows]

    def shift(p):
        return residual(np.vstack([f(p) for f in fns]), cc)

    np.testing.assert_allclose(shift(p0), 0.0, atol=0.00001)
    return asta, shift, deriv(asta), deriv(shift)


def calculate(method):
    rows = getrows()
    a0, shift, J, K = design()
    z0 = a0(p0)
    assert abs(np.dot(z0[:20], z0[:20]) - f0["vis_chi"]) < 0.001
    planes = np.array(
        [np.load(W / "meas" / f"{r['expnum']}.npz")["diff_stamp"] for r in rows]
    )
    f = interpolator(planes)
    group = np.array(
        [
            int(Time(r["mid"], format="mjd").iso[:4])
            - int(Time(r["mid"], format="mjd").iso[5:7] == "01")
            for r in rows
        ]
    )
    dates = np.array([int(r["mid"]) for r in rows])
    levels = np.array([r["dresponse"] for r in rows])
    w = np.minimum(levels, 3 * np.median(levels))
    oldobs = group < 2019
    starts = np.linalg.inv(
        np.linalg.cholesky(J.T @ J + np.einsum("nik,nil,n->kl", K, K, w**2))
    ).T
    B = J @ starts
    A = K @ starts
    raw = f(np.zeros((len(rows), 2)))

    def run(label, mask, ast, scale=0.5):
        def obj(x):
            dr = A @ x
            z = f(dr)
            s = stack(z[mask], w[mask]) if mask.any() else 0
            if method == "smooth":
                clip = (
                    z
                    - 0.15 * np.logaddexp(0, (z - 4) / 0.15)
                    + 0.15 * np.logaddexp(0, (-4 - z) / 0.15)
                )
                s = clip[mask] @ w[mask] / np.linalg.norm(w[mask])
            # Smooth penalty at the outer boundary. Flag solutions that reach it.
            edge = np.maximum(np.abs(dr[mask]) - 3.0, 0.0)
            return (
                0.5 * np.sum((z0[ast] + B[ast] @ x) ** 2)
                - 0.5 * scale * max(0, s) ** 2
                + 100 * np.sum(edge**2)
            )

        if method == "powell":
            opt = minimize(
                obj,
                np.zeros(6),
                method="Powell",
                options=dict(xtol=1.0e-6, ftol=1.0e-8, maxiter=160),
            )
        else:
            opt = minimize(
                obj,
                np.zeros(6),
                method="BFGS",
                jac="3-point" if method == "smooth" else None,
                options=dict(gtol=1.0e-5, maxiter=160),
            )
        p = p0 + starts @ opt.x
        dr = shift(p)
        z = f(dr)
        extra = dr - A @ opt.x
        obs = a0(p)
        groups = {}
        for name, g in [
            ("all", np.ones(len(z), bool)),
            ("old", oldobs),
            ("recent", ~oldobs),
            ("withheld", ~mask),
        ] + [(str(i), group == i) for i in sorted(set(group))]:
            if not g.any():
                continue
            groups[name] = dict(
                n=g.sum(),
                original=stack(raw[g], w[g]),
                score=stack(z[g], w[g]),
                max_shift=np.max(np.linalg.norm(dr[g], axis=1)),
                positive=np.sum(z[g] > 0),
            )
        el = full_elements(p)
        print(
            label,
            opt.success,
            np.round(
                [
                    *el[:3],
                    p[4],
                    np.max(abs(extra)),
                    np.max(abs(dr)),
                    groups["all"]["score"],
                    groups.get("withheld", {}).get("score", 0),
                ],
                5,
            ),
            flush=True,
        )
        return dict(
            p=p,
            state=physical(p),
            elements=el,
            success=bool(opt.success),
            message=opt.message,
            gradient=np.linalg.norm(opt.jac) if hasattr(opt, "jac") else None,
            criterion=obj(opt.x),
            at_frozen=obj(np.zeros(6)),
            edge=np.max(abs(dr)),
            max_linear_error=np.max(abs(extra)),
            vis_chi=obs[:20] @ obs[:20],
            hsc_residuals=obs[20:].reshape(3, 2) * 0.08,
            astrometry_chi=obs[ast] @ obs[ast],
            groups=groups,
            score_weight=scale,
        )

    n = len(w)
    base = np.ones(n, bool)
    ast = np.arange(26)
    cases = [
        ("all", base, ast),
        ("noAug", base, np.r_[0:20, 22:26]),
        ("noOct", base, ast[:22]),
        ("noHSC", base, ast[:20]),
        ("noVIS", base, ast[20:]),
        ("noOld", ~oldobs, ast),
        ("noRecent", oldobs, ast),
        ("no17", group != 2017, np.r_[0:20, 22:26]),
        ("noBright", ~np.isin(dates, dates[abs(raw) > 4]), ast),
        ("noG", np.array([r["band"] != "g" for r in rows]), ast),
        ("lower", base, ast, 0.2),
        ("higher", base, ast, 1.0),
    ]
    cases += [("omit" + str(y), group != y, ast) for y in sorted(set(group))]
    out = {}
    for spec in cases:
        out[spec[0]] = run(*spec)
    save(
        "local_" + method,
        clean(
            dict(
                frozen=f0["elements"],
                order=read("offsetfit")["ordering"],
                epoch=t0,
                astrometry_only=read("orbits")["2017_None_0.08"]["el"],
                cases=out,
            )
        ),
    )


if __name__ == "__main__":
    controls()
    calculate(cmd[0])
