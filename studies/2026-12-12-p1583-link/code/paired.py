from tiles import *
from refit import g, state, t0
from maps import WCS, mad, gaussian_filter, map_coordinates
from scipy.ndimage import maximum_filter
from scipy.stats import qmc
from astropy.time import Time


def prepare(i, f, inject=None):
    files = sorted(Path("/tmp/hsc583/pair" + str(i) + f).glob("*.fits"))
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


def paired(i):
    A = prepare(i, "R")
    B = prepare(i, "Z")
    print(i, len(A), len(B), flush=True)
    if min(len(A), len(B)) < 2:
        return dict(tile=i, n=[len(A), len(B)])
    k = i // 3 * 2
    p = g["p"][k]
    s = g["cov"][k]
    b = s[:, 4] / np.sqrt(s[4, 4])
    rv = g["rv"][k]
    L = np.linalg.cholesky((s - np.outer(b, b))[2:4, 2:4])
    vec = [np.zeros(6), np.r_[b, 0], np.r_[np.zeros(5), 0.1 / 1731.457]] + [
        np.r_[0, 0, v, 0, 0] for v in L.T
    ]
    states = [np.concatenate(state(p + v[:5], rv + v[5])) for v in vec]
    dates = Time([o[0] for o in A + B], format="mjd")
    q = propagate(np.array(states), t0, dates)
    P = (qmc.Sobol(4, seed=583 + i).random_base2(17) * 2 - 1) * [4, 4, 3, 3]
    P = P[abs(rv * 1731.457 + 0.1 * P[:, 1]) <= 4.60]
    ss = []
    wrong = []
    for j, (day, z, w) in enumerate(A + B):
        pix = w.all_world2pix(q[:, j], 0)
        xy = pix[0] + P @ (pix[1:] - pix[0])
        wrong.append(map_coordinates(z, (xy + [80, -90]).T[::-1], order=1, cval=np.nan))
        ss.append(map_coordinates(z, xy.T[::-1], order=1, cval=np.nan))

    def score(S):
        v = np.array(S)
        n = np.isfinite(v).sum(0)
        return np.where(
            n >= max(2, len(v) * 0.6),
            np.nansum(np.clip(v, -5, 5), 0) / np.sqrt(n),
            np.nan,
        )

    a, c = score(ss[: len(A)]), score(ss[len(A) :])
    d = score(ss)
    ok = np.isfinite(a + c + d)
    keep = np.where(ok & (a >= 4) & (c >= 4) & (d >= 7))[0]

    def counts(s):
        r, c = score(s[: len(A)]), score(s[len(A) :])
        v = score(s)
        return [
            int(np.isfinite(r + c + v).sum()),
            int(((r >= 4) & (c >= 4) & (v >= 7)).sum()),
        ]

    null = counts(wrong)
    inj = counts([x + 10 / np.sqrt(len(ss)) for x in ss])
    return dict(
        tile=i,
        n=[len(A), len(B)],
        null=null,
        injected=inj,
        valid=int(ok.sum()),
        peak=float(np.max(d[ok])) if ok.any() else None,
        passing=len(keep),
        top=[
            dict(par=P[j].tolist(), a=a[j], c=c[j], joint=d[j])
            for j in keep[np.argsort(-d[keep])[:5]]
        ],
    )


if __name__ == "__main__":
    out = []
    for i in ids:
        if not all(
            list(Path("/tmp/hsc583/pair" + str(i) + f).glob("*.fits")) for f in "RZ"
        ):
            continue
        out.append(paired(i))
        json.dump(out, open("results/paired.json", "w"), indent=1)
