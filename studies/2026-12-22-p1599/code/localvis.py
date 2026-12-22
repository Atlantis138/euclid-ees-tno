"""Relative local astrometric diagnostic on independent VIS detector sections."""

from scan import *
from scipy.spatial import cKDTree


def extract(k, loc):
    z = np.load(W / (k + ".npz"))
    x, y = float(z["x"]), float(z["y"])
    image, r, flg = z["ar"]
    h = fits.Header.fromstring(
        (W / "vis" / (k + ".%d.0.8640" % (loc[1] * 3))).read_bytes().decode()
    )
    w = WCS(h)
    bad = (flg.astype(int) & ~(1 << 24) != 0) | (r <= 0) | ~np.isfinite(r + image)
    a = np.where(bad, 0, image - np.nanmedian(image[~bad]))
    det = sep.extract(a, 4, err=np.where(bad, 1.0e10, r), mask=bad, minarea=4)
    refs = det[
        (det["flag"] == 0)
        & (det["b"] > 0.48)
        & (det["a"] < 2.6)
        & (det["b"] > 0.55 * det["a"])
        & (det["y"] > 6)
        & (det["y"] < len(a) - 6)
        & (np.hypot(det["x"] - x, det["y"] - y) > 60)
    ]
    if not len(refs):
        return np.empty((0, 2))
    u, v, flags = sep.winpos(a, refs["x"], refs["y"], 0.8, mask=bad)
    sn, err, fl = sep.sum_circle(a, u, v, 3.0, err=np.where(bad, 1.0e10, r), mask=bad)
    ok = (flags == 0) & (fl == 0) & (sn / err > 15) & np.isfinite(u + v)
    return w.all_pix2world(np.c_[u[ok], v[ok] + loc[3] - y], 0)


def relative(tag):
    loc = load(O / (tag + ".json"))["loc"]
    refs = {}
    for k, r in loc.items():
        if (
            type(r) == list
            and r[0] >= 10
            and k.endswith("L")
            and not k.startswith("sky")
        ):
            refs[k] = extract(k, r)
    out = {}
    for k, p in refs.items():
        off = {i: [] for i in range(len(p))}
        for j, q in refs.items():
            if k == j or not len(q):
                continue
            d, ii = cKDTree(q * [3582, 3600]).query(p * [3582, 3600])
            for i in np.where(d < 0.09)[0]:
                off[i].append((p[i] - q[ii[i]]) * [3582000, 3600000])
        shifts = [np.mean(z, axis=0) for z in off.values() if len(z) >= 2]
        out[k] = dict(
            n=len(p),
            matched=len(shifts),
            offset_mas=np.median(shifts, 0) if shifts else None,
            scatter_mas=np.std(shifts, 0) if shifts else None,
        )
        print(k, len(p), len(shifts), out[k]["offset_mas"], flush=True)
    return out


if __name__ == "__main__":
    dump(O / "localvis.json", {t: relative(t) for t in ["controls", "vis"]})
