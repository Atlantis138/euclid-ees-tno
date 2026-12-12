from local import *
from scipy.ndimage import map_coordinates, gaussian_filter
import matplotlib.pyplot as plt


def cut(k, ra, de):
    i = loc[k][1]
    w = WCS(fits.Header.fromstring((W / f"{k}.{3 * i}.0.8640").read_bytes().decode()))
    x, y = w.all_world2pix(ra, de, 0)
    if min(x, y, 2047 - x, 2065 - y) < 72:
        return
    a, b = int(x), int(y)
    im, f = [
        np.fromfile(W / f"{k}.full{j}", dtype=">i4" if j else ">f4").reshape(
            2066, 2048
        )[b - 70 : b + 71, a - 70 : a + 71]
        for j in [0, 2]
    ]
    bad = (f & ~(1 << 24) != 0) | ~np.isfinite(im)
    im = im - np.nanmedian(im[~bad])
    im[bad] = 0
    z = gaussian_filter(im, 0.86)
    z[gaussian_filter(bad.astype(float), 0.86) > 0.08] = np.nan
    U, V = np.meshgrid(np.arange(-60, 61) * 0.1, np.arange(-60, 61) * 0.1)
    xx, yy = w.all_world2pix(ra + U / 3582, de + V / 3600, 0)
    q = map_coordinates(z, [yy - b + 70, xx - a + 70], order=1)
    return q / mad(q)


def mad(q):
    return 1.4826 * np.nanmedian(abs(q - np.nanmedian(q)))


fig, axes = plt.subplots(1, 2, figsize=(9, 4))
for mode, ax in enumerate(axes):
    A = []
    wt = []
    for r in R:
        k = r["ID"]
        pos = (
            [float(r["ra"]), float(r["dec"])]
            if mode
            else [12.832268965274631, 5.751503548539299]
        )
        q = cut(k, *pos)
        if q is not None and np.isfinite(q[60, 60]):
            A.append(q)
            wt.append(np.sqrt(cov[k]["exp"]))
            print(k, end=" ")
    print()

    def calc(q, w):
        w = np.array(w)[:, None, None]
        b = np.nansum(q * w, 0) / np.sqrt(np.nansum(np.isfinite(q) * w * w, 0))
        return (b - np.nanmedian(b)) / mad(b)

    S = calc(A, wt)
    U, V = np.indices(S.shape) - 60
    i = np.unravel_index(np.nanargmax(np.where(U**2 + V**2 <= 144, S, np.nan)), S.shape)
    print(
        "center peak pos halves",
        S[60, 60],
        S[i],
        i,
        calc(A[::2], wt[::2])[i],
        calc(A[1::2], wt[1::2])[i],
    )
    ax.imshow(S, origin="lower", extent=(-6, 6, -6, 6), cmap="gray", vmin=-2, vmax=6)
    ax.add_patch(plt.Circle((0, 0), 1.2, fill=False, color="orange"))
    ax.set_title(["Fixed DECam position", "Moving Euclid position"][mode])
    ax.set_xlabel("East (arcsec)")
fig.tight_layout()
fig.savefig("results/static.png", dpi=120)
