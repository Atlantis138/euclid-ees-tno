"""HSC coverage of the profiled states. Boresights only."""

from fit import *
from astropy.coordinates import SkyCoord
from collections import Counter

prior = root.parent / "2026-12-22-p1589"


def grid():
    a = load(O / "family.json")
    g = a["grid"]
    return g, np.array([r["p"] for r in g])


if __name__ == "__main__":
    g, p = grid()
    stats = load(O / "family.json")["nominal"]
    post = []
    for rv in np.arange(-6.0, 6.01, 0.25):
        s = profile(None, rv, 0.2)
        if s["el"][0] > 0:
            post.append(s)
    best = stats["0.2"]["p"]
    visits = index()["visits"]
    c = SkyCoord(
        [r["ra_bore"] for r in visits],
        [r["dec_bore"] for r in visits],
        unit=(u.hourangle, u.deg),
    )
    rows = [
        dict(
            visit=r["visit"],
            center=[x.ra.deg, x.dec.deg],
            time=r["mjd"] + r["exptime"] / 172800.0,
            exptime=r["exptime"],
        )
        for x, r in zip(c, visits)
    ]
    rows += [
        {k: r[k] for k in ["visit", "center", "time", "exptime"]}
        for r in load(prior / "results/bores.json")["rows"]
    ]
    ps = np.vstack([best, [q["p"] for q in post], p])
    for day in sorted({int(r["time"]) for r in rows}):
        use = [r for r in rows if int(r["time"]) == day]
        t0m = np.mean([r["time"] for r in use])
        ts = Time([t0m - 0.45, t0m, t0m + 0.45], format="mjd")
        a = predict(ps, ts)
        for r in use:
            d = (r["time"] - t0m) / 0.45
            xy = (
                a[:, 1]
                + d * 0.5 * (a[:, 2] - a[:, 0])
                + d * d * 0.5 * (a[:, 2] + a[:, 0] - 2 * a[:, 1])
            )
            dist = np.linalg.norm(
                (xy - r["center"]) * [np.cos(np.deg2rad(r["center"][1])), 1.0], axis=1
            )
            r.update(
                nominal=dist[0],
                conditional=dist[: 1 + len(post)].min(),
                nearest=dist.min(),
                best=ps[dist.argmin(), 4:],
            )
        print(
            day,
            len(use),
            a[0, 1],
            np.min(
                [[r[k] for k in ["nominal", "conditional", "nearest"]] for r in use], 0
            ),
            sum(r["nearest"] < 0.78 for r in use),
            flush=True,
        )
    dump(O / "hsc.json", dict(conditional=post, rows=rows))
