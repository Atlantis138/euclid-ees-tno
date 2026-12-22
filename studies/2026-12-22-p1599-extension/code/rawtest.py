"""One unflatfielded i exposure, checked first on raw r controls."""

from forced import *
from scipy.spatial import cKDTree
import sep, re


def section(t):
    a, b, c, d = map(int, re.findall(r"\d+", t))
    return np.s_[min(c, d) - 1 : max(c, d), min(a, b) - 1 : max(a, b)]


def stars(a):
    a = np.ascontiguousarray(a, dtype="f")
    b = sep.Background(a)
    a = a - b.back()
    obs = sep.extract(a, 8 * b.globalrms)
    ok = (
        (obs["flag"] == 0)
        & (obs["b"] > 0.95)
        & (obs["a"] < 6)
        & (obs["b"] > 0.55 * obs["a"])
        & (obs["peak"] < 40000)
    )
    return np.c_[obs["x"][ok], obs["y"][ok]], a


def register(sc, ref):
    x, a = stars(sc)
    y, b = stars(ref)
    tree = cKDTree(x)
    dist, idx = tree.query(y, k=min(5, len(x)))
    d = (x[idx] - y[:, None, :])[dist < 65]
    g = np.histogram2d(d[:, 0], d[:, 1], bins=131, range=[[-65.5, 65.5]] * 2)[0]
    init = np.array(np.unravel_index(g.argmax(), g.shape)) - 65
    dist, idx = tree.query(y + init)
    ok = dist < 3
    mat = np.c_[np.ones(len(y)), y]
    for i in range(4):
        beta = np.linalg.lstsq(mat[ok], x[idx][ok], rcond=None)[0]
        err = np.linalg.norm(mat @ beta - x[idx], axis=1)
        ok = err < min(2.0, max(0.55, np.median(err[ok]) * 3))
    rms = np.sqrt(np.mean(err[ok] ** 2))
    return a, beta, dict(n=int(ok.sum()), rms=rms, init=init, beta=beta, matched=len(y))


def test(r):
    if "error" in r:
        return r
    a, h = fits.getdata(W / r["path"], 1, header=True)
    assert h["EXTNAME"] == r["ccd"]
    a = a.astype("f")
    for amp in "AB":
        sl = section(h["DATASEC" + amp])
        over = section(h["BIASSEC" + amp])
        a[sl] -= np.median(a[over], 1)[:, None]
        a[sl] -= np.median(a[sl])
    im = a[section(h["DATASEC"])]
    ref, hr = fits.getdata(
        (W if r["expnum"] == 135607 else cache) / r["ref"], 1, header=True
    )
    assert hr["EXTNAME"] == r["ccd"]
    data, beta, stats = register(im, ref)
    if stats["n"] < 10 or not stats["rms"] < 1:
        return dict(r, stats=stats, error="registration")
    w = WCS(hr).celestial
    c = np.array(r["pred"][0])
    loc = xy(w, c, np.vstack([sh, grid]))
    b = np.c_[np.ones(len(loc)), loc] @ beta
    center = b[0]
    i, j = np.rint(center).astype(int)
    left = max(0, i - 160)
    bot = max(0, j - 160)
    img = data[bot : j + 160, left : i + 160]
    z = gf(img, 2.0) - gf(img, 13.0)
    v = at(z, [b[:, 1] - bot, b[:, 0] - left], order=1, cval=np.nan)
    bg = v[1 : len(sh)]
    v = (v - np.nanmedian(bg)) / mad(bg)
    patch = v[len(sh) :].reshape(X.shape)
    sel = X**2 + Y**2 <= 5**2
    peak = np.unravel_index(np.nanargmax(np.where(sel, patch, -np.inf)), patch.shape)
    miss = np.hypot(X[peak], Y[peak]) * 0.25
    sky = v[1 : len(sh)]
    good = np.isfinite(sky)
    tail = (1 + (sky[good] >= v[0]).sum()) / (1 + good.sum())
    np.save(W / ("raw" + str(r["expnum"]) + ".npy"), patch)
    return dict(
        r,
        stats=stats,
        center=center,
        score=v[0],
        peak=patch[peak],
        offset=miss,
        tail=tail,
        nblank=good.sum(),
        peak_en=[-X[peak] * 0.25, Y[peak] * 0.25],
    )


if __name__ == "__main__":
    js = load(R / "rawfiles.json")
    out = []
    for r in js:
        if r["expnum"] == 135607 and not any(
            v.get("score", -1) >= 3 and v["offset"] <= 0.8 for v in out
        ):
            out.append(dict(r, blocked="control"))
            continue
        q = test(r)
        print(
            q.get("expnum"),
            q.get("error"),
            q.get("stats", {}).get("n"),
            q.get("stats", {}).get("rms"),
            q.get("score"),
            q.get("offset"),
            flush=True,
        )
        out.append(q)
    save("rawcheck", clean(out))
