"""Adapted from P1-583 VIS scan/get/fetch/measure at 5a21b2c."""

from base import *
from matplotlib.path import Path as Poly
from astropy.io import fits
from astropy.wcs import WCS
import warnings, sep, csv

warnings.filterwarnings("ignore")
tracks = load(A / "data/single_phase1.json")["tracks"]
t = next(t for t in tracks if t["name"] == cfg["target"])
p = np.array(t["stack_points"])[::2]
rows = {}
for o in load(A / "data/inventory.json")["obs"]:
    for f in o["vis"]:
        jd = f["mjd"] + 2400000.5 + (f["exp"] / 2 + 9.3) / 86400
        pos = p[0, 1:] + (jd - p[0, 0]) * (p[1, 1:] - p[0, 1:]) / (p[1, 0] - p[0, 0])
        if (
            o["id"] != "66335"
            and np.linalg.norm((pos - [f["ra"], f["dec"]]) * [0.994, 1]) > 0.9
        ):
            continue
        k = o["id"] + "_" + f["seq"] + ("L" if f["exp"] > 300 else "S")
        rows[k] = dict(
            jd=jd,
            pos=pos,
            exp=f["exp"],
            inside=bool(Poly(f["poly"]).contains_point(pos)),
            url="https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/VIS_QUAD/"
            + o["id"]
            + "/"
            + f["file"],
        )


def read(k, h, a=0, b=8640):
    s = 17280 + h * (8640 + ((2048 * 2066 * 4 + 2879) // 2880) * 2880) + a
    return fetch(f"vis/{k}.{h}.{a}.{b}", rows[k]["url"], (s, b)).read_bytes()


def head(t):
    k, i = t
    h = fits.Header.fromstring(read(k, 3 * i).decode())
    assert h["EXTNAME"].endswith(".SCI")
    return np.array([h["CRVAL1"], h["CRVAL2"]])


pool = Pool(10)


def measure(k):
    m, i, x, y, e = loc[k]
    z = np.load(W / (k + ".npz"))
    u, v = float(z["x"]), float(z["y"])
    im, r, f = z["ar"]
    bad = (f.astype(int) & ~(1 << 24) != 0) | (r <= 0) | ~np.isfinite(im + r)
    ix, iy = round(u), round(v)
    sl = np.s_[max(0, iy - 25) : iy + 26, max(0, ix - 25) : ix + 26]
    bg = np.nanmedian(np.where(bad[sl], np.nan, im[sl]))
    a = np.where(bad, 0, im - bg)
    err = np.where(bad, 1e20, r)
    X, Y, flags = sep.winpos(a, [u], [v], 0.8, mask=bad)
    xx, yy = X[0], Y[0]
    if not np.isfinite(xx + yy):
        xx, yy = u, v
    b, c = round(xx), round(yy)
    nb = bad[c - 2 : c + 3, b - 2 : b + 3].sum()

    def sn(x, y):
        F, E, _ = sep.sum_circle(a, [x], [y], 3, err=err, mask=bad)
        return round(F[0] / E[0], 2)

    h = fits.Header.fromstring(read(k, 3 * i).decode())
    ra, de = WCS(h).all_pix2world(x + xx - u, y + yy - v, 0)
    dx, dy = (np.array([ra, de]) - rows[k]["pos"]) * [3577, 3600]
    return [
        k,
        round((rows[k]["jd"] - p[0, 0]) * 24, 4),
        round(m, 1),
        nb,
        flags[0],
        sn(u, v),
        sn(xx, yy),
        round(dx, 3),
        round(dy, 3),
        float(ra),
        float(de),
    ]


base = np.array(list(pool.map(head, [("66342_0L", i) for i in range(144)])))
tri = [0, 21, 143]
print(base[tri], flush=True)
mat = np.c_[base, np.ones(144)] @ np.linalg.inv(np.c_[base[tri], np.ones(3)])


def job(k):
    try:
        pos = rows[k]["pos"]
        d = np.linalg.norm(
            (mat @ np.array([head((k, i)) for i in tri]) - pos) * [0.995, 1], axis=1
        )
        out = []
        for i in np.argsort(d)[:5]:
            if d[i] > max(0.05, d.min() + 0.001):
                break
            h = fits.Header.fromstring(read(k, 3 * i).decode())
            x, y = map(float, WCS(h).all_world2pix(*pos, 0))
            m = min(x, y, 2047 - x, 2065 - y)
            out.append((m, int(i), x, y, h["EXTNAME"]))
        m, i, x, y, e = max(out)
        if m >= -3:
            a = max(0, int(y) - 60)
            n = min(2066, int(y) + 61) - a
            ar = [
                np.frombuffer(
                    read(k, 3 * i + j, 8640 + a * 8192, n * 8192),
                    ">i4" if j == 2 else ">f4",
                ).reshape(n, 2048)
                for j in range(3)
            ]
            np.savez(W / (k + ".npz"), ar=ar, x=x, y=y - a)
        print(k, round(m, 1), e, flush=True)
        return k, [m, i, x, y, e]
    except Exception as ex:
        print(k, repr(ex), flush=True)
        return k, str(ex)


known = []
for a in tracks:
    if a["name"] not in ("P1-570", "P1-592"):
        continue
    for q in a["points"]:
        if q.get("used") and q["obs"] == "66335":
            k = next(k for k, v in rows.items() if q["file"] in v["url"])
            key = a["name"] + k
            rows[key] = dict(rows[k], pos=[q["ra"], q["dec"]])
            known.append(key)
new = []
for k, v in list(rows.items()):
    if v["inside"] and k.startswith("66"):
        new.append(k)
        if v["exp"] > 300:
            new.append("sky" + k)
            rows[new[-1]] = dict(v, pos=[12.992424566382326, 5.529462216459745])
dump(O / "coverage.json", rows)
for kind, keys in [("controls", known), ("vis", new)]:
    loc = dict(pool.map(job, keys))
    data = []
    loss = {}
    for k, r in loc.items():
        if not isinstance(r, list) or r[0] < 4:
            loss[k] = "edge" if isinstance(r, list) else "fetch"
            continue
        a = measure(k)
        if not np.isfinite(a[1:]).all():
            loss[k] = dict(reason="nonfinite", bad=int(a[3]), flags=int(a[4]))
        else:
            data.append(a)
    dump(
        O / (kind + ".json"),
        dict(
            loc=loc,
            loss=loss,
            columns="ID hours margin bad flag forced snr east north ra dec".split(),
            data=data,
        ),
    )
    print(kind, data, flush=True)
