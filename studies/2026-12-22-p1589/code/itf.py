"""ITF screen. Parse fixed width optical astrometry, preserving the original rows."""

from family import *
import gzip, collections, datetime
from scipy.spatial import cKDTree

pars = cfg["itf"]


def parse(l):
    d = base[int(l[15:19]), int(l[20:22])] + float(l[23:32])
    x = (
        15 * int(l[32:34]) + float(l[35:37]) / 4 + float(l[38:44]) / 240 + 180
    ) % 360 - 180
    y = (int(l[45:47]) + float(l[48:50]) / 60 + float(l[51:56]) / 3600) * (
        -1 if l[44] == "-" else 1
    )
    return d, x, y


def measure(a):
    t, x, y = a.T
    c = np.array([np.cos(np.deg2rad(y.mean())), 1])
    dt = (t - t.mean()) * 24
    return c, (dt @ (a[:, 1:] * c)) * 3600 / (dt @ dt)


base = {
    (y, m): (datetime.date(y, m, 1) - datetime.date(1858, 11, 17)).days - 1
    for y in range(1995, 2027)
    for m in range(1, 13)
}
H = (root.parents[1] / "brief/supplement/itf_H200024.txt").read_text().splitlines()
check = np.array([parse(l) for l in H])
assert (
    abs(np.linalg.norm(measure(check)[1]) - 2.58) < 0.04
    and abs(check[0, 0] - 58788.30427) < 1e-5
)


def paths():
    grid = load(O / "family.json")["grid"]
    ps = [
        r["p"]
        for r in grid
        if r["p"][5] % 1 == 0 and (r["p"][4] <= 60 or r["p"][4] % 4 == 0)
    ]
    nodes = np.arange(49710, 61415, 5)
    path = W / "ephem.npy"
    if not path.exists():
        a = predict(ps, Time(nodes, format="mjd")).transpose(1, 0, 2)
        a[:, :, 0] = np.rad2deg(np.unwrap(np.deg2rad(a[:, :, 0]), axis=0))
        a[:, :, 0] -= 360 * np.round(a[-1, :, 0] / 360)
        np.save(path, a)
    return CubicSpline(nodes, np.load(path), axis=0), ps


if __name__ == "__main__":
    T, ps = paths()
    print("nodes", len(ps), flush=True)
    bins = collections.defaultdict(list)
    bad = 0
    for n, l in enumerate(gzip.open(W / "itf.txt.gz", "rt", errors="replace")):
        try:
            d, x, y = parse(l)
        except (KeyError, ValueError, IndexError):
            bad += 1
            continue
        if abs(y) < 70 and -160 < x < 55:
            bins[int(d)].append((d, x, y, l.rstrip()))
    print("parsed", n, bad, flush=True)
    out = []
    tested = 0
    for day, rows in bins.items():
        pr = T(day + 0.5)
        a = np.array([r[:3] for r in rows])
        dist = cKDTree(pr).query(a[:, 1:])[0]
        groups = collections.defaultdict(list)
        for j in np.flatnonzero(dist < 3.5):
            l = rows[j][-1]
            if l[:12].strip():
                groups[l[:12].strip() + " " + l[77:80]].append(j)
        for key, idx in groups.items():
            if len(idx) < 2:
                continue
            b = a[idx]
            t = b[:, 0]
            if np.ptp(t) * 1440 < pars["min_minutes"]:
                continue
            c, v = measure(b)
            if np.linalg.norm(v) > pars["max_rate"]:
                continue
            tested += 1
            tm = t.mean()
            delta = np.linalg.norm((T(tm) - b[:, 1:].mean(0)) * c, axis=1)
            speed = T(tm, 1) * 150 * c
            dv = np.linalg.norm(speed - v, axis=1)
            accept = (delta < pars["radius_deg"]) & (
                dv
                < pars["rate_floor"] + pars["rate_tol"] * np.linalg.norm(speed, axis=1)
            )
            if accept.any() or "H200024" in key:
                i = np.argmin(delta + dv * 0.12 + 100 * ~accept)
                out.append(
                    dict(
                        key=key,
                        t=tm,
                        sep=delta[i] * 3600,
                        dv=dv[i],
                        measured=v,
                        pred=speed[i],
                        initial=ps[i],
                        lines=[rows[j][-1] for j in idx],
                        obs=b,
                    )
                )
    out.sort(key=lambda r: r["sep"])
    print("total", len(out), tested)
    for q in out[:20]:
        print(q["key"], q["t"], q["sep"], q["dv"], q["lines"][0])
    dump(
        O / "itf.json",
        dict(
            rows=n + 1,
            skipped=bad,
            tested=tested,
            states=len(ps),
            control=check,
            leads=out,
        ),
    )
