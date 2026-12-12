from download import *
from scipy.ndimage import gaussian_filter, map_coordinates
import warnings

warnings.filterwarnings("ignore")


def mad(a):
    return 1.4826 * np.nanmedian(abs(a - np.nanmedian(a)))


def prep(r):
    key = r["md5sum"]
    f = work / (key + ".fits")
    out = work / (key + ".npz")
    if out.exists() or not f.exists():
        return
    p5 = r["OBJECT"] == "P5_color"
    ra, de = (12.832268965274631, 5.751503548539299) if p5 else T(r["mjd"])[36]
    m = 70 if p5 else 230
    step = 0.263
    dx = np.arange(-m, m, step)
    U, V = np.meshgrid(dx, dx)
    field = np.full_like(U, np.nan, dtype="f")
    with fits.open(f) as hd:
        for h in hd[1:]:
            w = WCS(h.header)
            x, y = w.all_world2pix(ra, de, 0)
            if min(x, y, 2046 - x, 4094 - y) < -m / step - 8:
                continue
            x0 = max(0, int(x) - int(m / step) - 30)
            y0 = max(0, int(y) - int(m / step) - 30)
            im = h.section[
                y0 : min(4094, int(y) + int(m / step) + 30),
                x0 : min(2046, int(x) + int(m / step) + 30),
            ].astype(float)
            if im.size < 300:
                continue
            s = np.clip(h.header.get("FWHM", 4), 3, 9) / 2.355
            bg = np.nanmedian(im)
            a = np.nan_to_num(im - bg)
            sm = gaussian_filter(a, s) - gaussian_filter(a, 14)
            noise = mad(sm)
            if noise <= 0:
                continue
            sm = (sm - np.nanmedian(sm)) / noise
            # affine interpolation of local WCS on 40 pixel mesh
            from scipy.interpolate import RectBivariateSpline

            grid = np.linspace(-m, m, 51)
            X, Y = np.meshgrid(grid, grid)
            xx, yy = w.all_world2pix(
                ra + X / 3600 / np.cos(np.radians(de)), de + Y / 3600, 0
            )
            xx, yy = [RectBivariateSpline(grid, grid, q)(dx, dx) for q in [xx, yy]]
            val = map_coordinates(sm, [yy - y0, xx - x0], order=1, cval=np.nan)
            ok = (xx > 15) & (xx < 2031) & (yy > 15) & (yy < 4079) & np.isfinite(val)
            field[ok] = val[ok]
    np.savez(out, z=field, ra=ra, de=de, m=m)
    print(key, np.isfinite(field).mean(), flush=True)


if __name__ == "__main__":
    for r in json.load(open("results/jobs.json")).values():
        try:
            prep(r)
        except Exception as ex:
            print(repr(ex), flush=True)
