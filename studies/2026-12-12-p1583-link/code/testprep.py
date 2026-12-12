from tiles import *
from refit import g, state, t0
from maps import WCS, mad, gaussian_filter, map_coordinates
from scipy.ndimage import maximum_filter
from scipy.stats import qmc
from astropy.time import Time


def prepare(i, f, inject=None):
    files = sorted(Path("/tmp/hsc583/test" + str(i) + f).glob("*.fits"))
    if not files:
        return []
    t = Time([fits.getheader(p)["DATE-AVG"] for p in files], scale="tai").utc.mjd
    imgs = []
    ww = []
    for file in files:
        h = fits.open(file)
        a = h[1].data.astype(float)
        a[(h[3].data <= 0) | ~np.isfinite(h[3].data) | (a == 0)] = np.nan
        imgs.append(a - np.nanmedian(a))
        ww.append(WCS(h[1].header))
    imgs = np.array(imgs)
    o = []
    if inject:
        inject(imgs, ww, t, files)
    for j, day in enumerate(t):
        if int(day) != (58758 if f == "R" else 58779):
            continue
        refs = imgs[np.abs(t - day) > 1.25 / 24]
        if len(refs) < 2:
            continue
        a = imgs[j] - np.nanmedian(refs, axis=0)
        z = gaussian_filter(np.nan_to_num(a), 2.35)
        z[maximum_filter(~np.isfinite(a), 7)] = np.nan
        if not mad(z) > 0:
            continue
        o.append((day, (z - np.nanmedian(z)) / mad(z), ww[j]))
    return o
