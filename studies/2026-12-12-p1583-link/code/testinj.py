from testprep import *

D = np.array([(x, y) for x in range(-32, 33, 8) for y in range(-32, 33, 8)])


def trial(f, do):
    X = {}

    def add(imgs, ww, t, files):
        idx = [j for j, a in enumerate(t) if int(a) == (58758 if f == "R" else 58779)]
        sky = propagate(
            np.array([json.load(open("results/joint.json"))[jfit]["state"]]),
            t0,
            Time(t[idx], format="mjd"),
        )[0]
        for j, pos in zip(idx, sky):
            x, y = ww[j].all_world2pix((pos + D / [3600, 3600]), 0).T
            X[t[j]] = x, y
            if not do:
                continue
            flux = fits.getheader(files[j])["FLUXMAG0"] * 10 ** (-0.4 * mag)
            for u, v in zip(x, y):
                a, b = round(u), round(v)
                if min(a, b, imgs[j].shape[0] - b, imgs[j].shape[1] - a) < 14:
                    continue
                Y, Z = np.mgrid[b - 12 : b + 13, a - 12 : a + 13]
                ps = np.exp(-((Y - v) ** 2 + (Z - u) ** 2) / (2 * 2.35**2))
                imgs[j, b - 12 : b + 13, a - 12 : a + 13] += ps * flux / ps.sum()

    S = []
    for t, z, w in prepare(jfit, f, add):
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


for jfit in [0, 1]:
    for mag in [24.5, 25]:
        S = trial("R", True)
        a, b, c = map(stats, [S, S[::2], S[1::2]])
        print(
            jfit,
            mag,
            len(D),
            np.isfinite(a + b + c).sum(),
            ((a >= 7) & (b >= 3) & (c >= 3)).sum(),
            a[40],
            b[40],
            c[40],
            flush=True,
        )
