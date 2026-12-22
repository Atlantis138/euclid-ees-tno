"""Subpixel PS1 injections, actual warp coverage, and dispersion among the three grid nodes."""

from conditional import render, grades
from psfetch import *
from stack import gf, at, scale, mad

weights = dict(g=0.45, r=1.0, i=1.0, z=0.55)


def test(tag):
    data = load(R / ("ps1_" + tag + "_test.json"))
    jobs = {r["file"]: r for r in load(R / ("ps1_" + tag + ".json"))}
    rng = np.random.default_rng(par["seed"])
    phi = rng.uniform(0, 2 * np.pi, 4000)
    shift = (
        np.sqrt(rng.uniform(25, 400, len(phi)))[:, None]
        * np.c_[np.cos(phi), np.sin(phi)]
    )
    rows = data["rows"]
    bg = []
    inj = []
    for r in rows:
        with fits.open(D / "requests" / jobs[r["file"]]["local"]) as hd:
            img = hd[0].data.astype("f")
            h = hd[0].header
            pos = np.array(r["center"])
            xy = WCS(h).celestial.all_world2pix(pos + shift / scale(pos), 0)
            sig = r["seeing"] / 2.355
            good = np.isfinite(img)
            a = np.where(good, img - np.nanmedian(img), 0)
            z = gf(a, sig) - gf(a, 13)
            z[gf(good.astype("f"), sig) < 0.96] = np.nan
            vals = at(z, xy.T[::-1], order=1, cval=np.nan)
            bg.append((vals - np.nanmedian(vals)) / r["noise"])
            art, _ = render(xy[:100], sig, 13, 0)
            flux = h["EXPTIME"] * weights[r["band"]] * 10 ** (0.4 * (r["zp"] - 24.6))
            inj.append(art[:, 0, 0] * flux / r["noise"])
    bg = np.array(bg)
    inj = np.array(inj)
    w = np.array([weights[r["band"]] for r in rows])
    early = (
        np.array([r["mjd"] < Time("2012-01-01").mjd for r in rows])
        if tag != "control"
        else np.arange(len(rows)) < 4
    )

    def combine(sel, a):
        return np.nansum(np.clip(a, -4, 4) * w[sel, None], axis=0) / np.sqrt(
            np.sum(np.isfinite(a) * w[sel, None] ** 2, axis=0)
        )

    groups = [w > 0, early, ~early]
    eligible = np.logical_and.reduce(
        [np.isfinite(bg[g]).sum(0) >= 0.7 * g.sum() for g in groups]
    )
    fields = []
    for g in groups:
        z = combine(g, bg[g])
        m = np.isfinite(bg[g]).sum(0) >= 0.7 * g.sum()
        fields.append([np.median(z[m]), mad(z[m])])
    out = {}
    for mag in [23.0, 24.0, 24.6]:
        a = bg[:, :100] + inj * 10 ** (0.4 * (24.6 - mag))
        scores = np.array(
            [(combine(g, a[g]) - m) / s for g, (m, s) in zip(groups, fields)]
        )
        out[str(mag)] = grades(scores[0], scores[1:], eligible[:100])
    print(tag, [(k, round(v["median"], 2), v["passed"]) for k, v in out.items()])
    save("transfer_" + tag, out)


def diff(x):
    return (x + 180) % 360 - 180


def spread():
    q = load(R / "transport.json")

    def state(r):
        return CubicSpline(
            [v["s"] for v in q],
            [np.array(v["p"]) + r["t"] * np.array(v["axis"]) for v in q],
        )(r["s"])

    states = [state(r) for r in load(R / "frozen.json")] + [read("fit_link")["p"]]
    dates = Time([f"{y}-10-16T11:00:00" for y in range(2004, 2027)])
    sky = predict(states, dates, SUBARU)
    out = []
    for d, z in zip(dates, sky.transpose(1, 0, 2)):
        ds = np.linalg.norm(diff(z - z[0]) * scale(z[0]), axis=1)
        out.append(
            dict(date=d.isot, peak=z[0], second=ds[1], third=ds[2], nominal=ds[3])
        )
    ps = load(R / "ps1_peak_test.json")["rows"]
    old = load(R / "ps1_target_test.json")["rows"]
    center = predict(states, Time([r["mjd"] for r in ps], format="mjd"), F51)
    dr = np.linalg.norm(diff(center[0] - center[3]) * [0.995, 1], axis=1) * 3600
    oldexp = [r["mjd"] for r in old]
    save(
        "spread",
        dict(
            october=out,
            ps1_separation=dr,
            overlap=sum(min(abs(np.array(oldexp) - r["mjd"])) < 0.0001 for r in ps),
        ),
    )


if __name__ == "__main__":
    for tag in ["control", "target", "peak"]:
        test(tag)
    spread()
