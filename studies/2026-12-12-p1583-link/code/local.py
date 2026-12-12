from start import *
import sep
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
import warnings

warnings.filterwarnings("ignore")
W = Path("/tmp/p583")
loc = json.load(open(V / "loc.json"))


def cat(k):
    m, i, x, y, e = loc[k]
    z = np.load(W / (k + ".npz"))
    im, r, f = z["ar"]
    v = float(z["y"])
    bad = (f.astype(int) & ~(1 << 24) != 0) | (r <= 0) | ~np.isfinite(im + r)
    a = np.where(bad, 0, im - np.nanmedian(im[~bad]))
    t = sep.extract(a, 3, err=np.where(bad, 1e9, r), mask=bad)
    t = t[
        (t["peak"] > 7 * np.median(r[~bad]))
        & (t["flag"] == 0)
        & (t["a"] < 4)
        & (t["b"] > 0.55)
    ]
    h = fits.Header.fromstring((W / f"{k}.{3 * i}.0.8640").read_bytes().decode())
    w = WCS(h)
    ra, de = w.all_pix2world(t["x"], t["y"] + y - v, 0)
    return np.c_[ra * 3582, de * 3600], np.unique(
        f[round(v) - 2 : round(v) + 3, round(x) - 2 : round(x) + 3].astype(int)
    ).tolist()


cats = {r["ID"]: cat(r["ID"])[0] for r in R}
for k, q in cats.items():
    off = []
    for j, o in cats.items():
        if j == k:
            continue
        d, i = cKDTree(o).query(q)
        off.extend(q[d < 0.15] - o[i[d < 0.15]])
    print(k, len(q), len(off), np.round(np.median(off, 0) * 1000, 1) if off else "-")
print("66342", cat("66342_3L")[1])
stars = np.genfromtxt("/tmp/gaia.csv", delimiter=",", skip_header=1)
ga = stars[:, :2] * [3582, 3600] + np.nan_to_num(stars[:, 2:4]) * 0.008
for k, q in cats.items():
    d, i = cKDTree(ga).query(q)
    print(
        "Gaia",
        k,
        (d < 0.25).sum(),
        np.round((q[d < 0.25] - ga[i[d < 0.25]]) * 1000, 1).tolist(),
    )
