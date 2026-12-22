"""Regrid calibrated, PSF-filtered frames. Use only within-night templates."""

from hs import *
import fitsio
from scipy.ndimage import gaussian_filter as gf, map_coordinates as at, maximum_filter
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares
from functools import lru_cache
import warnings

warnings.filterwarnings("ignore", category=RuntimeWarning)


def mad(a):
    return 1.4826 * np.nanmedian(abs(a - np.nanmedian(a)))


def scale(center):
    return np.array([3600 * np.cos(np.radians(center[1])), 3600])


def setup(center, nx, ny, pix):
    return (
        np.array(center),
        np.arange(-nx, nx + 1) * pix,
        np.arange(-ny, ny + 1) * pix,
    )


def xy(g, sky):
    center, x, y = g
    return (np.array(sky) - center) * scale(center) / (x[1] - x[0]) + [
        len(x) // 2,
        len(y) // 2,
    ]


def skyxy(g, xpix):
    c, x, y = g
    return c + (np.array(xpix) - [len(x) // 2, len(y) // 2]) * (x[1] - x[0]) / scale(c)


def filename(v, c):
    return W / "corr" / f"{v['visit']}-{c}.fits"


def meta(f):
    h = fitsio.FITS(str(f))
    pr = h[0].read_header()
    with fits.open(f) as hd:
        w = WCS(hd[1].header)
    p = np.array(h[7].read()["_comp"][0][: 81**2]).reshape(81, 81)
    assert tuple(np.unravel_index(p.argmax(), p.shape)) in [
        (i, j) for i in (39, 40, 41) for j in (39, 40, 41)
    ]
    p = p / p.sum()
    fwhm = 2 * np.sqrt(np.sum(p > 0.5 * p.max()) / np.pi) * 0.5
    zp = 31.4 - 2.5 * np.log10(float(h[13].read()["calibrationMean"][0]))
    mjd = Time(pr["DATE-AVG"], scale="tai").utc.mjd
    return (
        h,
        w,
        p,
        dict(
            id=f.name,
            field=pr["OBJECT"],
            exp=pr["EXPTIME"],
            filter=pr["FILTER01"],
            mjd=mjd,
            zp=zp,
            fwhm=fwhm * 0.168,
            corners=w.calc_footprint(),
        ),
    )


def render(f, g, inj=None):
    center, x, y = g
    h, w, p, r = meta(f)
    ax, ay = [np.linspace(a[0], a[-1], 13) for a in (x, y)]
    X, Y = np.meshgrid(ax, ay)
    u, v = w.all_world2pix(center[0] + X / scale(center)[0], center[1] + Y / 3600, 0)
    i, j = max(int(u.min()) - 35, 0), max(int(v.min()) - 35, 0)
    k, l = min(int(u.max()) + 36, 2048), min(int(v.max()) + 36, 4176)
    if k - i < 20 or l - j < 20:
        return None, r
    data, mask, var = [h[idx][j:l, i:k] for idx in range(1, 4)]
    valid = ((mask & 1951) == 0) & (var > 0) & np.isfinite(data + var)
    var0 = float(np.nanmedian(np.where(valid[::6, ::6], var[::6, ::6], np.nan)))
    valid &= var < 5 * var0
    s = max(r["fwhm"] / 2.355 / 0.168, 1.0)
    if inj is not None:
        for ra, de, mag in inj:
            a, b = w.all_world2pix(ra, de, 0)
            a, b = float(a) - i, float(b) - j
            if 14 < a < k - i - 14 and 14 < b < l - j - 14:
                sx, sy = [slice(int(q) - 12, int(q) + 13) for q in (a, b)]
                yy, xx = np.mgrid[sy, sx]
                ps = np.exp(-0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / s**2)
                data[sy, sx] += ps / ps.sum() * 10 ** (0.4 * (r["zp"] - mag))
    bg = np.nanmedian(np.where(valid[::6, ::6], data[::6, ::6], np.nan))
    a = np.where(valid, data - bg, 0).astype("f")
    # Difference of Gaussians and aperture correction from the CCD's PSFEx core.
    sm = gf(a, s) - gf(a, 3 * s)
    response = (gf(p, s * 2) - gf(p, 6 * s))[40, 40] * 4
    sm *= 10 ** (0.4 * (27 - r["zp"])) / response
    sm[gf((~valid).astype("f"), s) > 0.10] = np.nan
    sm[:9] = sm[-9:] = np.nan
    sm[:, :9] = sm[:, -9:] = np.nan
    r.update(
        sigma=mad(sm[::5, ::5]),
        valid_fraction=valid.mean(),
        background=bg,
        variance=var0,
    )
    if not np.isfinite(r["sigma"]) or not r["sigma"] > 0:
        return None, r
    X, Y = [RectBivariateSpline(ay, ax, a)(y, x).astype("f") for a in [u - i, v - j]]
    z = at(sm, [Y, X], order=1, cval=np.nan)
    return z, r


def build(g, day, cc, inj=None, selected=None):
    frames = []
    ts = []
    info = []
    for v in anchors(True, day):
        if selected and v["visit"] not in selected:
            continue
        z = None
        for c in cc:
            f = filename(v, c)
            if not f.exists():
                continue
            a, r = render(f, g, None if inj is None else inj[v["visit"]])
            info.append(r)
            if a is None:
                continue
            if z is None:
                z = a
            else:
                np.copyto(z, a, where=~np.isfinite(z))
        if z is not None:
            frames.append(z)
            ts.append(r["mjd"])
    return np.array(frames), np.array(ts), info


def difference(a):
    # Linear temporal mean. The moving signal's attenuation is included in injections.
    diff = a - np.nanmean(a, axis=0)
    return diff


def stack(a, shift, step=1):
    # Pixel displacements from a common epoch. Integer-grid stacking on a uniform lattice.
    ny, nx = a.shape[1:]
    num = np.zeros((ny, nx), "f")
    count = np.zeros_like(num)
    for img, (dx, dy) in zip(a, shift):
        u, v = int(round(dx)), int(round(dy))
        sl = (slice(max(-v, 0), min(ny, ny - v)), slice(max(-u, 0), min(nx, nx - u)))
        cut = img[max(v, 0) : min(ny, ny + v), max(u, 0) : min(nx, nx + u)]
        ok = np.isfinite(cut)
        np.add(num[sl], cut, out=num[sl], where=ok)
        count[sl] += ok
    z = num / np.sqrt(count)
    z[count < max(2, 0.6 * len(a))] = np.nan
    b = z[::step, ::step]
    sig = mad(b)
    return (z - np.nanmedian(b)) / sig, sig


def sample(a, coords):
    return at(a, np.moveaxis(coords[..., ::-1], -1, 0), order=1, cval=np.nan)


def get(a, coords):
    return np.array([sample(img, q) for img, q in zip(a, coords)])


def evaluate(g, frames, preds):
    c, x, y = g
    dxy = xy(g, preds)
    m = dxy.mean(0)
    z, s = stack(difference(frames), dxy - m)
    return dict(
        fixed=sample(z, m[None])[0],
        rms=s,
        positive=int(np.sum(get(difference(frames), dxy[:, None]) > 0)),
        frames=len(frames),
    )


if __name__ == "__main__":
    from scipy.interpolate import CubicSpline

    k = load(O / "308933.json")
    path = CubicSpline(k["mjd"], k["sky"])
    out = {}
    for day, c in [(15, "044"), (16, "043"), (17, "043")]:
        ts = [
            v["mjd"] + 75 / 86400 for v in anchors(True, day) if filename(v, c).exists()
        ]
        if len(ts) < 3:
            continue
        g = setup(path(np.mean(ts)), 180, 180, 0.2)
        a, t, info = build(g, day, [c])
        pred = path(t)
        z = evaluate(g, a, pred)
        print(day, z, flush=True)
        out[day] = dict(
            check=z,
            info=info,
            opposite=evaluate(g, a, 2 * pred.mean(0) - pred),
            halves=[evaluate(g, a[i::2], pred[i::2]) for i in range(2)],
        )
        dump(O / "known_stack.json", out)
