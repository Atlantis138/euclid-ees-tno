"""Static-rejected scan of 2019 HSC warps. Filtered-pixel scores calibrated by offset tracks."""

from subextra import *
from stack import scale, mad, at, gf
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

profiles = load(O / "profile.json")
s = np.array([r["s"] for r in profiles])
pars = np.array([r["p"] for r in profiles])
grid = np.linspace(-3.44, 3.44, 1721)
rng = np.random.default_rng(5892027)
shift = np.r_[0.0, rng.uniform(5, 40, 500) * rng.choice([-1.0, 1.0], 500)]


def read(source, day):
    imgs = []
    ts = []
    names = []
    with tarfile.open(W / ("warp/" + source + ".tar")) as tar:
        for m in tar:
            if not m.name.endswith(".fits"):
                continue
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                hd = h[0].header
                tm = Time(hd["DATE-AVG"], scale="tai").utc.mjd
                if int(tm) != day:
                    continue
                a = h[1].data.astype("f")
                valid = (h[2].data & 6047 == 0) & np.isfinite(a)
                if len(h) > 3 and h[3].data is not None:
                    v = h[3].data
                    valid &= (v > 0) & np.isfinite(v)
                if valid.mean() < 0.001:
                    continue
                if not imgs:
                    w = WCS(h[1].header)
                    center = w.all_pix2world([[10.0, 10.0]], 0)
                else:
                    xy = WCS(h[1].header).all_world2pix(center, 0)
                    assert np.max(abs(xy - 10)) < 0.1 and a.shape == imgs[0].shape
                b = np.nanmedian(a[valid])
                a = np.where(valid, a - b, 0)
                z = gf(a, 2.1) - gf(a, 8)
                good = gf(valid.astype("f"), 2.1) > 0.93
                z[~good] = np.nan
                sig = mad(z)
                if not sig > 0:
                    continue
                imgs.append((z - np.nanmedian(z)) / sig)
                ts.append(tm)
                names.append(m.name.split("/")[-1])
    print(source, len(imgs), ts[:1], ts[-1:], flush=True)
    if not imgs:
        return
    return np.array(imgs), np.array(ts), w, names


def tile(source, control=False):
    obj = read(source, 59137 if control else 58758)
    if obj is None:
        return
    a, t, w, names = obj
    if control:
        k = load(O / "308933.json")
        pos = CubicSpline(k["mjd"], k["sky"])(t)
        path = pos[None] + s[:, None, None] * np.array([1 / 3580.0, 0])
    else:
        fn = track(Time(t, format="mjd"))
        path = np.array([fn(p) for p in pars])
    v = (path[44, 0] - path[42, 0]) * scale(path[43, 0])
    normal = np.array([-v[1], v[0]]) / np.linalg.norm(v)
    dx = np.array([-40, 0, 40])
    sky = path[None] + dx[:, None, None, None] * normal / scale(path[43, 0])
    xy = w.all_world2pix(sky.reshape(-1, 2), 0).reshape(sky.shape)
    base = CubicSpline(s, xy[1], axis=0)(grid)
    slopes = CubicSpline(s, (xy[2] - xy[0]) / 80, axis=0)(grid)
    scores = []
    for sel in (slice(None), slice(None, None, 2), slice(1, None, 2)):
        z = a[sel] - np.nanmean(a[sel], axis=0)
        n = np.zeros((len(shift), len(grid)), int)
        total = np.zeros_like(n, dtype="f")
        lo = np.full_like(n, np.inf, float)
        hi = -lo
        for im, b, sl, tm in zip(
            z,
            base[:, sel].transpose(1, 0, 2),
            slopes[:, sel].transpose(1, 0, 2),
            t[sel],
        ):
            q = b[None] + sl[None] * shift[:, None, None]
            val = at(im, [q[:, :, 1], q[:, :, 0]], order=1, cval=np.nan)
            ok = np.isfinite(val)
            n += ok
            total[ok] += np.clip(val[ok], -10, 10)
            lo[ok] = np.minimum(lo[ok], tm)
            hi[ok] = np.maximum(hi[ok], tm)
        y = total / np.sqrt(n)
        y[(n < (6 if sel.step is None else 3)) | ((hi - lo) * 24 < 0.5)] = np.nan
        scores.append(y)
    return np.array(scores), names


def run(control=False):
    names = ["control"] if control else ["2019-10-02R", "wing-1", "wing1"]
    info = {}
    merged = np.full((3, len(shift), len(grid)), np.nan)
    for name in names:
        if not (W / ("warp/" + name + ".tar")).exists():
            continue
        r = tile(name, control)
        if r is None:
            continue
        a, labels = r
        info[name] = labels
        np.copyto(merged, a, where=~np.isfinite(merged))
    for j in range(3):
        sky = merged[j, 1:]
        if np.isfinite(sky).any():
            merged[j] = (merged[j] - np.nanmedian(sky)) / mad(sky)
    tag = "warp_control" if control else "warp_2019"
    z, b, c = merged
    if not np.isfinite(z[0]).any():
        print("no coverage")
        dump(O / (tag + ".json"), dict(info=info, valid=0))
        return
    valid = (b >= 3) & (c >= 3) & np.isfinite(z)
    test = np.where(valid, z, -100)
    mx = test.max(1)
    i = test[0].argmax() if mx[0] > -100 else np.nanargmax(z[0])
    conv = lambda a: np.where(np.isfinite(a), a, -999)
    out = dict(
        info=info,
        best=grid[i],
        scores=conv(merged[:, 0, i]),
        valid=int(np.isfinite(z[0]).sum()),
        offset_valid=np.isfinite(z[1:]).sum(1),
        nominal=conv(merged[:, 0, 860]),
        p=(1 + np.sum(mx[1:] >= mx[0])) / 501,
        maxima=mx,
        grid=grid,
        scan=conv(merged[:, 0]),
    )
    print(
        tag,
        out["best"],
        out["scores"],
        out["p"],
        out["valid"],
        min(out["offset_valid"]),
        flush=True,
    )
    dump(O / (tag + ".json"), out)


if __name__ == "__main__":
    run(cmd[0] == "control")
