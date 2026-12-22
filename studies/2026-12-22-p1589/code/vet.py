"""Fit motion, displacement, flux and PSF dilation before and after temporal projection."""

from stack import *
from fit import track, solve, residual, physical, t0, elements, short
from scipy.interpolate import CubicSpline
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy import units as u


def measure(g, ts, imgs, path, blank):
    # Empirical noise for the exact shifts, independently recomputed for each subset.
    pred = xy(g, path(ts))
    val = get(
        difference(imgs), pred[:, None, :] + blank[None, :, :] / (g[1][1] - g[1][0])
    )
    count = np.isfinite(val).sum(axis=0)
    score = np.nansum(val, axis=0) / np.sqrt(count)
    score[count < max(2, len(ts) * 0.7)] = np.nan
    z = (score - np.nanmedian(score[1:])) / mad(score[1:])
    good = z[1:][np.isfinite(z[1:])][:500]
    assert len(good) == 500 and np.isfinite(z[0])
    return dict(
        z=z[0],
        positive=int(np.sum(val[:, 0] > 0)),
        per_frame=val[:, 0],
        n=count[0],
        exceed=int(np.sum(good >= z[0])),
        p=(1 + np.sum(good >= z[0])) / 501,
        draws=np.where(np.isfinite(z[1:]))[0][499] + 1,
        controls=good,
    )


def psffit(day, c, path):
    ts = []
    observed = []
    psfs = []
    err = []
    hlist = []
    for v in anchors(True, day):
        h, w, p, r = meta(filename(v, c))
        ts.append(r["mjd"])
        hlist.append((h, w, p, r))
    ts = np.array(ts)
    dt = (ts - ts.mean()) * 24
    cen = path(ts.mean())
    co = scale(cen)
    pred = (path(ts) - cen) * co
    X, Y = [a * 0.168 for a in np.meshgrid(np.arange(-58, 59), np.arange(-42, 43))]
    for h, w, p, r in hlist:
        x, y = w.all_world2pix(cen[0] + X / co[0], cen[1] + Y / co[1], 0)
        i, j = max(0, int(x.min()) - 5), max(0, int(y.min()) - 5)
        l, k = min(4176, int(y.max()) + 7), min(2048, int(x.max()) + 7)
        a, b, v = [h[ih][j:l, i:k] for ih in (1, 2, 3)]
        valid = (b & 1951 == 0) & (v > 0) & np.isfinite(a + v)
        bg = np.median(a[valid])
        f = 10 ** (0.4 * (27 - r["zp"]))
        im = at(np.where(valid, (a - bg) * f, 0), [y - j, x - i], order=3)
        im[at(valid.astype("f"), [y - j, x - i], order=1) < 0.99] = np.nan
        observed.append(im)
        err.append(f * np.sqrt(np.median(v[valid])))
        # Rotate the 0.5 pixel PSFEx central basis into local sky axes.
        psfs.append(
            at(p, [40 + 2 * (y - y[42, 58]), 40 + 2 * (x - x[42, 58])], order=3) * 4.0
        )
    cube = np.array(observed, dtype=float)
    err = np.array(err)
    ok = (np.isfinite(cube).all(0)) & (
        np.min(
            (
                (X[None] - pred[:, 0, None, None]) ** 2
                + (Y[None] - pred[:, 1, None, None]) ** 2
            ),
            0,
        )
        < 1.8**2
    )
    obs = cube[:, ok]
    xx, yy = X[ok], Y[ok]

    def fit(free=False, direct=False):
        def model(params):
            d = params[:2] + (dt[:, None] * params[4:6] if free else 0)
            off = pred + d
            dilation = params[3]
            return (
                np.array(
                    [
                        at(
                            z,
                            [
                                42 + (yy - v) / (0.168 * dilation),
                                58 + (xx - u) / (0.168 * dilation),
                            ],
                            order=1,
                        )
                        for z, (u, v) in zip(psfs, off)
                    ]
                )
                * params[2]
                / dilation**2
            )

        def res(params):
            r = obs - model(params)
            if not direct:
                r = r - r.mean(axis=0)
            return (r / err[:, None]).ravel()

        fit = least_squares(
            res,
            [0.0, 0.0, 9.0, 1.0] + ([0.0, 0.0] if free else []),
            bounds=(
                [-1, -1, 0, 0.4] + ([-1, -1] if free else []),
                [1, 1, 500, 2.5] + ([1, 1] if free else []),
            ),
            loss="soft_l1",
            x_scale="jac",
            diff_step=1e-4,
        )
        z = fit.x
        return dict(
            params=z,
            mag=27 - 2.5 * np.log10(z[2]),
            radec=cen + z[:2] / co,
            formal=np.sqrt(np.linalg.pinv(fit.jac.T @ fit.jac).diagonal()),
        )

    m = fit()
    dr = fit(direct=True)
    fr = fit(free=True)
    print("fits", day, m["mag"], m["params"], dr["params"], fr["params"], flush=True)
    rate = np.polyfit(dt, pred, 1)[0]
    return (
        dict(
            mjd=ts.mean(),
            input=cen,
            rate=rate,
            measured_rate=rate + fr["params"][4:6],
            epochs=ts,
            psf=m,
            direct=dr,
            motion=fr,
            n_pixels=ok.sum(),
        ),
        cube,
        pred,
    )


def process(day, c, path, ax, seed, hold=False):
    fit, cube, pred = psffit(day, c, path)
    rng = np.random.default_rng(seed + day)
    phi = rng.uniform(0, 2 * np.pi, 6000)
    radial = np.sqrt(rng.uniform(25, 120**2, len(phi)))
    blank = np.vstack([[0, 0], radial[:, None] * np.c_[np.cos(phi), np.sin(phi)]])
    g = setup(fit["input"], 544, 544, 0.24)
    a, ts, info = build(g, day, [c])
    checks = [
        measure(g, ts[q], a[q], path, blank)
        for q in [slice(None), slice(None, None, 2), slice(1, None, 2)]
    ]
    print("scores", day, [r["z"] for r in checks], flush=True)
    fit.update(scores=checks, frames=info)
    if hold:
        fit["shifts"] = blank[: checks[0]["draws"] + 1]
    width = 35
    y, x = np.mgrid[-width : width + 1, -width : width + 1]

    def moving(d, p):
        return np.nanmean(
            [
                at(img, [42 + y + v / 0.168, 58 + x + u / 0.168], order=1, cval=np.nan)
                for img, (u, v) in zip(d, p)
            ],
            axis=0,
        )

    def fixed(d):
        return np.nanmean(d, axis=0)[42 - width : 43 + width, 58 - width : 59 + width]

    panels = [
        fixed(cube[: len(cube) // 2]),
        fixed(cube[len(cube) // 2 :]),
        moving(cube, pred),
        moving(difference(cube), pred),
    ]
    for k in [0, 1]:
        panels.append(moving(difference(cube[k::2]), pred[k::2]))
    for j, (el, im) in enumerate(zip(ax, panels)):
        im = gf(np.nan_to_num(im), 1.4)
        sig = mad(im)
        el.imshow(
            im,
            cmap="gray",
            origin="lower",
            vmin=-3 * sig,
            vmax=max(sig * 6, np.percentile(im, 99.7)),
        )
        u, v = (
            pred[: len(cube) // 2].mean(0)
            if j == 0
            else pred[len(cube) // 2 :].mean(0) if j == 1 else [0, 0]
        )
        el.add_patch(
            plt.Circle(
                (width + u / 0.168, width + v / 0.168),
                6,
                fill=False,
                color="#febc44",
                lw=1,
            )
        )
        el.set_xticks([])
        el.set_yticks([])
    ax[0].set_ylabel(f"Oct {day}", fontsize=12)
    return fit


def run(name, p, ccds):
    fig, axes = plt.subplots(
        len(ccds),
        6,
        figsize=(13, 2.32 * len(ccds) + 0.3),
        squeeze=False,
        layout="constrained",
    )
    out = []
    for a, label in zip(
        axes[0],
        [
            "Early · fixed sky",
            "Late · fixed sky",
            "Motion stack",
            "Temporal difference",
            "Odd · difference",
            "Even · difference",
        ],
    ):
        a.set_title(label, fontsize=11)
    for ax, (d, c) in zip(axes, ccds):
        if p is None:
            k = load(O / "308933.json")
            path = CubicSpline(k["mjd"], k["sky"])
        else:
            ts = np.linspace(59122 + d + 0.4, 59122 + d + 0.61, 24)
            path = CubicSpline(ts, track(Time(ts, format="mjd"))(p))
        out.append(process(d, c, path, ax, cfg["seed"], d == 14))
        dump(O / (name + ".json"), out)
    fig.savefig(O / (name + ".png"), dpi=160)
    return out


def groups(rows, sig=0.08):
    return [
        (track(Time([r["mjd"]], format="mjd")), np.array([r["psf"]["radec"]]), sig)
        for r in rows
    ]


if __name__ == "__main__":
    if cmd[0] == "control":
        run("control_vet", None, [(15, "044"), (16, "043"), (17, "043")])
    elif cmd[0] == "train":
        p = load(O / "shortlist_central.json")[0]["approximate"]["p"]
        rows = run("training", p, [(15, "025"), (16, "025"), (17, "024")])
        z = solve(p, groups(rows))
        print(z["p"], z["el"], z["chi2"], z["z"][-6:], z["p5_res"])
        dump(O / "fit_train.json", z)
    elif cmd[0] == "hold":
        run("hold", load(O / "fit_train.json")["p"], [(14, cmd[1])])
