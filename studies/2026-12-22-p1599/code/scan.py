"""Single-night survey on common-pixel HSC warps. Pixel coordinates increase west, north."""

from tiles import *
from scipy.ndimage import gaussian_filter as gf, maximum_filter, map_coordinates as at
import sep

pix = 0.168


def mad(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(abs(x - np.median(x))) if len(x) else np.nan


def see(a, v, s):
    q = sep.extract(a, 10 * s, mask=~v, minarea=6)
    ok = (q["flag"] == 0) & (q["b"] > 1.1) & (q["b"] > 0.65 * q["a"]) & (q["a"] < 4.5)
    return (
        float(np.clip(np.percentile(np.sqrt(q[ok]["a"] * q[ok]["b"]), 30), 1.35, 2.7))
        if ok.sum() >= 3
        else 2.0
    )


def read(name, do=None):
    imgs = []
    info = []
    with tarfile.open(W / ("warp/" + name + ".tar")) as tar:
        for m in tar:
            if not m.name.endswith(".fits"):
                continue
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                hd = h[0].header
                tm = Time(hd["DATE-AVG"], scale="tai").utc.mjd
                a = h[1].data.astype("f")
                var = h[3].data
                valid = (
                    (h[2].data & 6047 == 0)
                    & np.isfinite(a)
                    & np.isfinite(var)
                    & (var > 0)
                )
                if valid.mean() < 0.005:
                    continue
                if not imgs:
                    w = WCS(h[1].header)
                    corners = w.calc_footprint()
                else:
                    assert (
                        abs(
                            WCS(h[1].header).all_world2pix(corners, 0)
                            - w.all_world2pix(corners, 0)
                        ).max()
                        < 0.05
                        and a.shape == imgs[0].shape
                    )
                a -= np.median(a[valid])
                a[~valid] = 0
                sig = mad(a[valid][::5])
                seeing = see(a, valid, sig)
                if do:
                    do(a, valid, tm, w, seeing)
                sm = gf(a, 2) - gf(a, 7)
                sm[gf(valid.astype("f"), 2) < 0.92] = np.nan
                err = mad(sm[::3, ::3])
                if not err > 0:
                    continue
                sm -= np.nanmedian(sm[::3, ::3])
                imgs.append(sm)
                info.append(
                    dict(
                        id=m.name[-11:-5],
                        t=tm,
                        err=err,
                        seeing=seeing,
                        noise=sig,
                        zp=2.5 * np.log10(hd["FLUXMAG0"]),
                        valid=np.isfinite(sm).mean(),
                    )
                )
    assert len(set(q["id"] for q in info)) == len(imgs)
    assert all(abs(q["zp"] - 27) < 0.001 for q in info)
    return np.array(imgs), w, info


def cal(a, info):
    weight = np.array([1 / q["err"] ** 2 for q in info], dtype="f")
    sky = np.zeros(a.shape[1:], "f")
    den = sky.copy()
    for im, w in zip(a, weight):
        sky += np.nan_to_num(im) * w
        den += np.isfinite(im) * w
    sky /= np.maximum(den, 1)
    for im, w in zip(a, weight):
        im -= sky
        im[den < 1.35 * w] = np.nan
        im *= np.sqrt(w)
        np.clip(im, -15, 15, out=im)
    return sky


def motion(w, info, p=None):
    times = [q["t"] for q in info]
    d = int(times[0])
    arr = np.r_[d + 0.37, times]
    if p is None:
        z = load(O / "2013 SE106.json")
        sky = CubicSpline(z["mjd"], z["sky"])(arr)
    else:
        sky = track(Time(arr, format="mjd"))(p)
    xy = w.all_world2pix(sky, 0)
    return xy[0], xy[1:] - xy[0]


def groups(info):
    n = len(info)
    t = np.array([q["t"] % 1 for q in info])
    early = t < 8 / 24
    return np.array(
        [np.ones(n, bool), early, ~early, np.arange(n) % 2 == 0, np.arange(n) % 2 == 1]
    )


def stack(a, delta, gr, step=2):
    ny, nx = a.shape[1:]
    shape = (4, (ny + step - 1) // step, (nx + step - 1) // step)
    totals = np.zeros(shape, "f")
    num = np.zeros(shape, "i2")
    for j, (im, (dx, dy)) in enumerate(zip(a, np.rint(delta).astype(int))):
        x0 = max(0, (-dx + step - 1) // step)
        y0 = max(0, (-dy + step - 1) // step)
        if x0 * step >= nx or y0 * step >= ny:
            continue
        sub = im[
            y0 * step + dy : min(ny, ny + dy) : step,
            x0 * step + dx : min(nx, nx + dx) : step,
        ]
        ok = np.isfinite(sub)
        sub = np.where(ok, sub, 0)
        for k in (int(gr[2, j]), 2 + j % 2):
            sl = (k, slice(y0, y0 + len(sub)), slice(x0, x0 + sub.shape[1]))
            totals[sl] += sub
            num[sl] += ok
    n = num[0] + num[1]

    def score(t, c):
        z = t / np.sqrt(np.maximum(c, 1))
        z[c < 2] = np.nan
        ref = z[::3, ::3] if z.size > 1e5 else z
        med = np.nanmedian(ref)
        scale = mad(ref)
        return (z - med) / scale, (med, scale)

    vals = [score(totals[0] + totals[1], n)] + [
        score(u, v) for u, v in zip(totals, num)
    ]
    return np.array([q[0] for q in vals]), np.array([q[1] for q in vals]), num


def sample(a, xy):
    return np.array(
        [at(im, pt[::-1, None], order=1, cval=np.nan)[0] for im, pt in zip(a, xy)]
    )


def empirical(v, gr, norm):
    return (
        np.nansum(np.where(gr, v, 0), axis=1)
        / np.sqrt(np.sum(np.isfinite(v) & gr, axis=1))
        - norm[:, 0]
    ) / norm[:, 1]


def control(k):
    a, w, info = read(k)
    cal(a, info)
    b, d = motion(w, info)
    gr = groups(info)
    z, norm, num = stack(a, d, gr, 1)
    v = sample(a, b + d)
    g = np.indices(z[0].shape)
    r = np.hypot(g[0] - b[1], g[1] - b[0])
    y, x = np.unravel_index(
        np.nanargmax(np.where(r < 1.8 / pix, z[0], np.nan)), r.shape
    )
    print(
        k,
        len(info),
        b,
        empirical(v, gr, norm),
        z[:, y, x],
        ([x, y] - b) * pix,
        flush=True,
    )
    return dict(
        name=k,
        info=info,
        fixed=empirical(v, gr, norm),
        max=z[:, y, x],
        offset=([x, y] - b) * pix,
        good=np.sum(np.isfinite(v) & gr, axis=1),
        norm=norm,
    )


if __name__ == "__main__":
    dump(O / "validation.json", [control(k) for k in ["SER", "SEG"]])
