from shift import *
from scipy.ndimage import maximum_filter


def test(j):
    files = sorted(Path("/tmp/hsc583/test" + str(j) + "R").glob("*.fits"))
    dates = Time([fits.getheader(f)["DATE-AVG"] for f in files], scale="tai")
    pos = propagate(
        np.array([json.load(open("results/joint.json"))[j]["state"]]), t0, dates
    )[0]
    imgs = []
    cent = []
    for f, (ra, de) in zip(files, pos):
        h = fits.open(f)
        x, y = WCS(h[1].header).all_world2pix(ra, de, 0)
        cent.append((x, y))
        a = h[1].data.astype(float)
        a[(h[3].data <= 0) | ~np.isfinite(h[3].data) | (a == 0)] = np.nan
        imgs.append(a - np.nanmedian(a))
    imgs = np.array(imgs)
    acc = []
    dx, dy = np.meshgrid(np.arange(-170, 171), np.arange(-170, 171))
    for i, (x, y) in enumerate(cent):
        ok = abs(dates.mjd - dates.mjd[i]) > 1.25 / 24
        if ok.sum() < 2:
            continue
        a = imgs[i] - np.nanmedian(imgs[ok], 0)
        z = gaussian_filter(np.nan_to_num(a), 2.5)
        z[maximum_filter(~np.isfinite(a), 7)] = np.nan
        q = map_coordinates(z, [y + dy, x + dx], order=1, cval=np.nan)
        if mad(q) > 0:
            acc.append(q / mad(q))
    A = np.array(acc)
    print(j, A.shape, flush=True)
    for B in (A, A[::2], A[1::2]):
        b = np.nanmean(B, 0)
        b[np.isfinite(B).sum(0) < len(B) * 0.6] = np.nan
        b = (b - np.nanmedian(b)) / mad(b)
        print(
            "sn",
            b[170, 170],
            np.nanmax(b[167:174, 167:174]),
            np.nanmax(b),
            np.isfinite(B[:, 170, 170]).sum(),
        )
    np.save("/tmp/hs" + str(j), A)


for j in range(2):
    test(j)
