"""Fit a static reference to each archive image and estimate relative depth on Gaia stars."""

from templates import *
from stack import gf, at, mad
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import binary_erosion, gaussian_filter1d
from astropy.time import Time
from astropy.wcs import WCS
from astropy.io import fits
import warnings

warnings.filterwarnings("ignore")
band_response = dict(g=0.45, r=1.0, i=1.0, z=0.55)


def stellar(img, w, sig, stars, tm):
    # Interpolate the central amplitude of the actual filter on Gaia stars.
    ra, de, e, n, g, b = stars.T
    dt = Time(tm, format="mjd").jyear - 2016.0
    xx, yy = w.all_world2pix(
        ra + dt * e / 3.6e6 / np.cos(np.deg2rad(de)), de + dt * n / 3.6e6, 0, quiet=True
    )
    i = np.flatnonzero(
        (xx > 55) & (yy > 55) & (xx < img.shape[1] - 55) & (yy < img.shape[0] - 55)
    )
    if len(i) < 4:
        return None
    y, x = np.mgrid[-46:47, -46:47]
    X = np.rint(xx[i]).astype(int)
    Y = np.rint(yy[i]).astype(int)
    data = img[Y[:, None, None] + y, X[:, None, None] + x]
    px = np.arange(-46, 47)

    def kern(t, off):
        a = np.exp(-0.5 * ((px - off[:, None]) / t) ** 2)
        return a / a.sum(1, keepdims=True)

    def amp(t):
        return np.einsum("ijk,ij,ik->i", data, kern(t, yy[i] - Y), kern(t, xx[i] - X))

    v = amp(sig) - amp(14.0)
    ok = (v > 0) & np.isfinite(v) & (np.max(data, axis=(1, 2)) < 10000)
    a = v[ok] * 10 ** (0.4 * (g[i[ok]] - 24.6))
    if len(a) < 4:
        return None
    return dict(n=len(a), amp=np.median(a), scatter=mad(a))


def project(w, ws, image, shape):
    y, x = [np.linspace(0, k - 1, 25) for k in shape]
    X, Y = np.meshgrid(x, y)
    p = ws.all_world2pix(w.all_pix2world(np.c_[X.ravel(), Y.ravel()], 0), 0, quiet=True)
    xx, yy = [
        RectBivariateSpline(y, x, arr.reshape(Y.shape))(
            np.arange(shape[0]), np.arange(shape[1])
        ).astype("f")
        for arr in p.T
    ]
    valid = np.isfinite(image)
    im = at(np.nan_to_num(image), [yy, xx], order=1, cval=np.nan)
    ok = at(valid.astype("f"), [yy, xx], order=1) > 0.999
    return im, ok & np.isfinite(im)


def subtract(sc, ref, good, sig):
    # Several smoothing kernels approximate the PSF transfer between the two cameras.
    a = np.where(good, sc - np.nanmedian(sc[good]), 0.0)
    r = np.where(good, ref - np.nanmedian(ref[good]), 0.0)
    b = gf(a, sig) - gf(a, 14.0)
    sky = gf(r, 14.0)
    base = gf(r, sig)
    basis = [
        base - sky,
        gf(r, 1.43 * sig) - sky,
        gf(r, 2.0 * sig) - sky,
        *np.gradient(base),
    ]
    use = good & (np.abs(b) < 80 * mad(b[good]))
    ii = np.flatnonzero(use)
    if len(ii) < 2500:
        raise ValueError("little uncontaminated overlap")
    # uniform positions for fitting, limit the memory cost on large cutouts
    ii = ii[:: max(1, len(ii) // 65000)]
    M = np.array([j.ravel()[ii] for j in basis], dtype=float).T
    vec = b.ravel()[ii].astype(float)
    if np.linalg.norm(M) == 0:
        raise ValueError("blank template")
    weights = np.ones(len(vec))
    for _ in range(4):
        norm = M.T @ (M * weights[:, None])
        coeff = np.linalg.solve(
            norm + np.eye(5) * 1e-6 * np.trace(norm), M.T @ (weights * vec)
        )
        d = vec - M @ coeff
        weights = np.minimum(1, 3 * mad(d) / np.maximum(np.abs(d), 1e-10))
    d = b.copy()
    for k, layer in zip(coeff, basis):
        d -= k * layer
    noise = mad(d[good])
    if not np.isfinite(noise) or noise <= 0:
        raise ValueError("bad residual scatter")
    z = (d - np.nanmedian(d[good])) / noise
    z[~good] = np.nan
    return z, dict(noise=noise, raw_noise=mad(b[good]), kernel=coeff, good=good.mean())


def process(args):
    job, ref, stars = args
    out = []
    if "key" not in ref:
        return [dict(id=job["md5sum"], error="no reference")]
    p = D / "requests" / ref["key"]
    with fits.open(p) as hd:
        sky = hd[0].data.squeeze().astype("f")
        w = WCS(hd[0].header).celestial
    for f in job["files"]:
        cache = D / "maps" / Path(f).with_suffix(".npz").name
        cache.parent.mkdir(exist_ok=True)
        info = dict(
            id=job["md5sum"],
            file=f,
            path=cache.name,
            template=ref["key"],
            band=job["ifilter"][0],
            group=job["group"],
        )
        try:
            if cache.exists():
                out.append(load(cache.with_suffix(".json")))
                continue
            with fits.open(W / f) as hd:
                header = hd[1].header
                image = hd[1].data.astype("f")
                sig = np.clip(header.get("FWHM", 4.0), 3.0, 9.0) / 2.355
                ws = WCS(header).celestial
                mjd = (
                    Time(hd[0].header["DATE-OBS"]).mjd
                    + hd[0].header["EXPTIME"] / 172800.0
                )
            img, valid = project(w, ws, image, sky.shape)
            mask = valid & np.isfinite(sky)
            good = gf(mask.astype("f"), 5.0) > 0.999
            if good.sum() < 4000:
                raise ValueError("too little overlap")
            z, stats = subtract(img, sky, good, sig)
            cal = stellar(image, ws, sig, stars, mjd)
            if cal is None:
                raise ValueError("too few calibration stars")
            response = cal["amp"] * band_response[info["band"]] / stats["noise"]
            info.update(stats, stellar=cal, response=response, sig=sig, mjd=mjd)
            dump(cache.with_suffix(".json"), info)
            np.savez(cache, z=z)
        except Exception as e:
            info.update(error=str(e)[:150])
        out.append(info)
    return out


def make(ctrl):
    tag = "control" if ctrl else "target"
    r = sample_rows(ctrl)
    templates = load(R / ("templates_" + tag + ".json"))
    assert [j["md5sum"] for j in r] == [j["id"] for j in templates]
    stars = catalogue(ctrl)
    rows = []
    for i, ls in enumerate(
        Pool(3).map(process, [(job, q, stars) for job, q in zip(r, templates)])
    ):
        rows += ls
        print(i, [(j.get("response", j.get("error"))) for j in ls], flush=True)
        save("maps_" + tag, rows)


if __name__ == "__main__":
    make(cmd[0] == "control")
