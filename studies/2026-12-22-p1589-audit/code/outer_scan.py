"""Deduplicate visits and scan virgin CCDs. Ineligible and missing points stay separate."""

from common import *
from fit import track, W84, Time
from stack import gf, mad, at, scale, WCS, fits
from scipy.interpolate import CubicSpline
from itertools import groupby
import warnings

warnings.filterwarnings("ignore")
wt = dict(g=0.45, r=1.0, i=1.0, z=0.55)
curve = read("profile")
nodes = np.array([r["s"] for r in curve])
rng = np.random.default_rng(par["seed"])
shifts = np.r_[0, rng.uniform(5, 50, 500) * rng.choice([-1, 1], 500)]


def sample(file, coords, grid, vals):
    co = scale(coords[43])
    tangent = (coords[44] - coords[42]) * co
    normal = np.array([-tangent[1], tangent[0]]) / np.linalg.norm(tangent)
    with fits.open(file) as hd:
        h = hd[1].header
        w = WCS(h).celestial
        pts = w.all_world2pix(
            (
                coords[None, :, :] + np.array([-51, 0, 51])[:, None, None] * normal / co
            ).reshape(-1, 2),
            0,
            quiet=True,
        ).reshape(3, len(nodes), 2)
        lo = np.maximum(np.floor(pts.min((0, 1))).astype(int) - 100, 0)
        hi = np.minimum(
            np.ceil(pts.max((0, 1))).astype(int) + 100, [h["NAXIS1"], h["NAXIS2"]]
        )
        if np.any(hi - lo < 35):
            return
        img = hd[1].section[lo[1] : hi[1], lo[0] : hi[0]].astype("f")
        sig = np.clip(h.get("FWHM", 4), 3.0, 9.0) / 2.355
    ok = np.isfinite(img)
    v = np.where(ok, img - np.nanmedian(img), 0)
    z = gf(v, sig) - gf(v, 14)
    noise = mad(z[ok])
    if not noise > 0:
        return
    z = (z - np.nanmedian(z)) / noise
    z[~ok] = np.nan
    z[:16] = z[-16:] = np.nan
    z[:, :16] = z[:, -16:] = np.nan
    p, c, q = CubicSpline(nodes, pts - lo, axis=1)(grid).astype("f")
    d = (q - p) * 0.5
    b = 0.5 * (q + p) - c
    for j in range(0, len(vals), 50):
        out = vals[j : j + 50]
        u = (shifts[j : j + 50, None, None] / 51.0).astype("f")
        pos = c + u * (d + u * b)
        a = at(z, [pos[:, :, 1], pos[:, :, 0]], order=1, cval=np.nan)
        np.copyto(out, a, where=np.isnan(out))


def safe(x):
    return np.where(np.isfinite(x), x, -999)


def scan(ctrl):
    if ctrl:
        jobs = [
            dict(
                id=r["md5sum"],
                band=r["ifilter"][0],
                actual=r["mjd"],
                half=i % 2,
                file=f,
                sky=r["sky"],
            )
            for i, r in enumerate(read("aux_jobs")["control"])
            for f in r["files"]
        ]
    else:
        jobs = [r for r in load(R / "outer_jobs.json") if "actual" in r]
    grid = np.linspace(-2, 2, 401 if ctrl else 10001)
    shape = (2, len(shifts), len(grid))
    Z = np.zeros(shape, "f")
    W2 = np.zeros_like(Z)
    cnt = np.zeros(shape, "B")
    nights = cnt.copy()
    prior_day = None
    log = []
    for key, group in groupby(jobs, key=lambda r: r["id"]):
        vals = np.full(shape[1:], np.nan, "f")
        for r in group:
            if ctrl:
                coords = r["sky"] + np.c_[nodes * 2, np.zeros_like(nodes)] / scale(
                    r["sky"]
                )
                base = W
            else:
                fn = track(Time([r["actual"]], format="mjd"), W84)
                coords = np.array([fn(a["p"])[0] for a in curve])
                base = D / "requests"
            sample(base / r["file"], coords, grid, vals)
        m = r["half"]
        w = wt[r["band"]]
        valid = np.isfinite(vals)
        if int(r["actual"]) != prior_day:
            seen = np.zeros_like(valid)
            prior_day = int(r["actual"])
        nights[m] += valid & ~seen
        seen |= valid
        cnt[m] += valid
        W2[m] += w * w * valid
        Z[m] += w * np.where(valid, np.clip(vals, -4, 4), 0)
        log.append(dict(id=key, half=m, days=prior_day, fraction=valid[0].mean()))
        print(key[:6], m, valid[0].mean(), flush=True)

    def norm(z, v):
        x = z / np.sqrt(v)
        if not np.isfinite(x[1:]).any():
            return x
        return (x - np.nanmedian(x[1:])) / mad(x[1:])

    a, b = [norm(z, v) for z, v in zip(Z, W2)]
    z = norm(Z.sum(0), W2.sum(0))
    valid = (
        (cnt.min(0) >= 3)
        & (nights.min(0) >= (1 if ctrl else 2))
        & np.isfinite(z + a + b)
    )
    passed = valid & (a >= 3) & (b >= 3) & (z >= 7)
    mx = safe(np.nanmax(np.where(valid, z, np.nan), axis=1))
    idx = np.argmax(np.where(valid[0], z[0], -999))
    out = dict(
        log=log,
        grid=grid,
        shifts=shifts,
        maxima=mx,
        joint=safe(z[0]),
        A=safe(a[0]),
        B=safe(b[0]),
        valid=valid.sum(1),
        cnt=cnt[:, 0],
        nights=nights[:, 0],
        passed=passed.sum(1),
        diagnostic_max=safe(np.nanmax(z[0])),
        center=safe(z[0, len(grid) // 2]),
    )
    if valid[0].any():
        out.update(
            best=dict(
                s=grid[idx],
                z=z[0, idx],
                a=a[0, idx],
                b=b[0, idx],
                n=cnt[:, 0, idx],
                d=nights[:, 0, idx],
                n_controls=sum(mx[1:] != -999),
                higher=sum(mx[1:] >= mx[0]),
            )
        )
    save("outer_" + ("control" if ctrl else "scan"), out)
    print(out.get("best"), out["center"], out["valid"][0], out["passed"][0])
    if ctrl:
        assert out["center"] > 4


if __name__ == "__main__":
    scan(True)
    scan(False)
