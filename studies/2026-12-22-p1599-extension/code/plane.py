"""Full 2D short-arc conditional scan without any 2017 observations or P5 in its state selection."""

from shared import *
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter as gf, map_coordinates as at

par = load(here / "config/plane.json")
ref = read("orbits")[par["input"]]
p = np.array(ref["p"])
cov6 = np.array(ref["cov"])
C2 = np.linalg.cholesky(cov6[4:, 4:])
direction = np.linalg.solve(C2, cov6[4:, :]).T
rad = par["radius"]
knots = np.linspace(-rad, rad, par["coarse_nodes"])


def octdata():
    rows = list(csv.DictReader((old / "results/residuals2019.csv").open()))[:2]
    assert all("Oct" in r["source"] for r in rows)
    return [
        (
            track(Time([r["time_utc"]])),
            np.array([[float(r["ra_deg"]), float(r["dec_deg"])]]),
        )
        for r in rows
    ]


def profile_xy(pt):
    v = p + direction @ pt
    obs = octdata()

    def fun(x):
        u = np.r_[x, v[4:]]
        return np.concatenate(
            [short(u)] + [residual(fn(u), pos).ravel() / 0.08 for fn, pos in obs]
        )

    fit = least_squares(fun, v[:4], x_scale="jac", diff_step=2.0e-6, method="lm")
    assert fit.success
    v[:4] = fit.x
    return dict(z=pt, p=v, chi=fit.fun @ fit.fun, a=elements(physical(v), t0)[0])


def jobs():
    source = {}
    for tag in par["training"]:
        for r in read("jobs_" + tag):
            if not r.get("files"):
                continue
            a = load(cache / "decam" / (r["md5sum"] + ".json"))[0]
            tm = Time(a["DATE-OBS"]).mjd + a["EXPTIME"] / 172800.0
            exp = a["EXPNUM"]
            if exp not in source or "_v1." in r["archive_filename"]:
                source[exp] = dict(
                    id=r["md5sum"],
                    files=r["files"],
                    mid=tm,
                    expnum=exp,
                    group=2 if tag == "validation" else int(r["caldat"] >= "2023"),
                    band=r["ifilter"][0],
                )
    return sorted(source.values(), key=lambda v: v["mid"])


def interp(z):
    return RectBivariateSpline(knots, knots, np.array(z).reshape(len(knots), -1))


def design():
    system()
    grid = [profile_xy(np.array([x, y])) for x in knots for y in knots]
    tests = [
        profile_xy(v)
        for v in np.random.default_rng(par["seed"]).uniform(-rad, rad, (12, 2))
    ]
    assert abs(grid[len(grid) // 2]["chi"] - ref["chi2"]) < 0.01
    print("computed", len(grid), flush=True)
    jobs0 = jobs()
    slopes = []
    errs = []
    for r in jobs0:
        fn = track(Time([r["mid"]], format="mjd"), W84)
        pos = np.vstack([fn(q["p"]) for q in grid])
        r["pos"] = pos
        exact = np.vstack([fn(q["p"]) for q in tests])
        approx = np.array(
            [interp(z)(*np.array([j["z"] for j in tests]).T, grid=False) for z in pos.T]
        ).T
        errs.append(np.max(abs(residual(approx, exact))))
        derivs = np.gradient(
            pos.reshape(len(knots), len(knots), 2) * 3600, knots, knots, axis=(0, 1)
        )
        slopes.append(np.max(np.linalg.norm(derivs, axis=-1), axis=(1, 2)))
    slope = np.max(slopes, axis=0)
    size = np.minimum(
        par["max_n_per_axis"],
        2 * np.ceil(rad * slope / par["step_goal_arcsec"]).astype(int) + 1,
    )
    print(
        "grid",
        size,
        "slopes",
        slope,
        "error",
        max(errs),
        len(jobs0),
        Counter(r["group"] for r in jobs0),
        flush=True,
    )
    save(
        "design",
        dict(size=size, slopes=slope, errors=errs, nodes=grid, tests=tests, imgs=jobs0),
    )


def mesh():
    d = load(R / "design.json")
    x, y = [np.linspace(-rad, rad, n) for n in d["size"]]
    allowed = (
        (x[:, None] ** 2 + y[None, :] ** 2 <= rad**2)
        & (interp([q["chi"] for q in d["nodes"]])(x, y) < ref["chi2"] + 25)
        & (interp([q["a"] for q in d["nodes"]])(x, y) > 0)
    )
    return d, x, y, allowed


if __name__ == "__main__":
    design()
