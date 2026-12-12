from paired import *

D = np.array([(x, y) for x in range(-32, 33, 8) for y in range(-32, 33, 8) if x or y])


def trial(f, do):
    X = {}

    def add(imgs, ww, t, files):
        idx = [j for j, a in enumerate(t) if int(a) == (58758 if f == "R" else 58779)]
        sky = propagate(g["s"][24:25], t0, Time(t[idx], format="mjd"))[0]
        for j, pos in zip(idx, sky):
            x, y = ww[j].all_world2pix((pos + D / [3600, 3600]), 0).T
            X[t[j]] = x, y
            if not do:
                continue
            flux = fits.getheader(files[j])["FLUXMAG0"] * 10 ** (
                -0.4 * (24.5 if f == "R" else 24)
            )
            for u, v in zip(x, y):
                a, b = round(u), round(v)
                if min(a, b, imgs[j].shape[0] - b, imgs[j].shape[1] - a) < 14:
                    continue
                Y, Z = np.mgrid[b - 12 : b + 13, a - 12 : a + 13]
                ps = np.exp(-((Y - v) ** 2 + (Z - u) ** 2) / (2 * 2.35**2))
                imgs[j, b - 12 : b + 13, a - 12 : a + 13] += ps * flux / ps.sum()

    S = []
    for t, z, w in prepare(36, f, add):
        x, y = X[t]
        S.append(map_coordinates(z, [y, x], order=1, cval=np.nan))
    return S


def stats(s):
    n = np.isfinite(s).sum(0)
    return np.where(
        n >= max(2, len(s) * 0.6),
        np.nansum(np.clip(s, -5, 5), axis=0) / np.sqrt(n),
        np.nan,
    )


for do in [False, True]:
    r = trial("R", do)
    z = trial("Z", do)
    a, b, c = map(stats, [r, z, r + z])
    print(
        do,
        len(D),
        np.isfinite(a + b + c).sum(),
        ((a >= 4) & (b >= 4) & (c >= 7)).sum(),
        np.nanmedian(a),
        np.nanmedian(b),
        np.nanmedian(c),
        flush=True,
    )
