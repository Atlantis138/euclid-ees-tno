"""Measure raw and opposite-time patches on HSC warp pixels. No resampling between filters."""

from search import *

rad = 19
Y, X = np.mgrid[-rad : rad + 1, -rad : rad + 1]


def collect(name, points, info):
    points = np.array(points)
    n = len(info)
    hdr = {v["id"]: i for i, v in enumerate(info)}
    data = np.full((len(points), n, n, len(X), len(X)), np.nan, "f")
    with tarfile.open(W / ("warp/" + name + ".tar")) as tar:
        for m in tar:
            if m.name[-11:-5] not in hdr:
                continue
            j = hdr[m.name[-11:-5]]
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                w = WCS(h[1].header)
                a = h[1].data.astype("f")
                var = h[3].data
                a[(h[2].data & 6047 != 0) | ~np.isfinite(var) | (var <= 0)] = np.nan
                data[:, j] = at(
                    a,
                    [points[:, :, 1, None, None] + Y, points[:, :, 0, None, None] + X],
                    order=1,
                    cval=np.nan,
                )
    return data, w


def fitpsf(a, r=6, radfit=8):
    ok = np.isfinite(a) & (X**2 + Y**2 < radfit**2)
    if ok.sum() < 55 or np.sum(ok & (X**2 + Y**2 < 8)) < 14:
        return None
    u, v, f = X[ok], Y[ok], a[ok].astype(float)

    def res(p):
        x, y, s, b, h = p
        return b + h * np.exp(-((u - x) ** 2 + (v - y) ** 2) / (2 * s * s)) - f

    guess = np.nanmax(np.where(X * X + Y * Y < 16, a, np.nan)) - np.median(f)
    ans = least_squares(
        res,
        [0, 0, 2, np.median(f), np.clip(guess, 0.01, 200)],
        bounds=([-r, -r, 0.8, -np.inf, 0], [r, r, 6, np.inf, 10000]),
    )
    x, y, s, b, h = ans.x
    flux = h * 2 * np.pi * s * s
    return dict(
        dx=x,
        dy=y,
        width=s,
        sky=b,
        peak=h,
        flux=flux,
        mag=27 - 2.5 * np.log10(max(flux, 1e-6)),
        rms=np.std(ans.fun),
        noise=mad(a[X**2 + Y**2 > 10**2]),
    )


def avg(arr, weight, axis=0):
    wt = weight[..., None, None] * np.isfinite(arr)
    return np.nansum(arr * wt, axis=axis) / wt.sum(axis=axis)


def measure(data, path, info, w):
    n = len(info)
    gr = groups(info)
    t = np.array([v["t"] for v in info])
    wt = np.array([v["noise"] ** -2 for v in info])
    see = np.array([v["seeing"] for v in info])
    raw = data[np.arange(n), np.arange(n)]
    ref = avg(data, wt[:, None] * (gr[1, :, None] != gr[1, None, :]))
    results = []
    imgs = []
    for g in [gr[1], gr[2], gr[0]]:
        ok = np.isfinite(raw) & np.isfinite(ref)
        use = g & (ok[:, rad - 2 : rad + 3, rad - 2 : rad + 3].mean(axis=(1, 2)) > 0.80)
        mask = np.where(ok, 1.0, np.nan)
        a, b = [avg(z * mask, use * wt) for z in (raw, ref)]
        dif = a - b
        imgs.append([a, b, dif])
        q = fitpsf(dif)
        if not q or not use.any():
            results.append(None)
            continue
        tm = np.average(t[use], weights=wt[use])
        cent = np.average(path[use], axis=0, weights=wt[use]) + [q["dx"], q["dy"]]
        q.update(
            mjd=tm,
            xy=cent,
            pos=w.all_pix2world([cent], 0)[0],
            n=int(use.sum()),
            seeing=np.average(see[use], weights=wt[use]),
            used=np.where(use)[0],
            ref=fitpsf(b, 2),
            raw=fitpsf(a),
        )
        q["ratio"] = q["width"] / q["seeing"]
        results.append(q)
    return results, imgs


def draw(path, images, title):
    fig, axes = plt.subplots(
        len(images),
        3,
        figsize=(6.8, len(images) * 2.32),
        squeeze=False,
        layout="constrained",
    )
    for i, group in enumerate(images):
        sig = mad(group[-1][X * X + Y * Y > 64])
        for j, a in enumerate(group):
            ax = axes[i, j]
            ax.imshow(
                a,
                origin="lower",
                cmap="gray",
                vmin=-2.6 * sig,
                vmax=5 * sig,
                extent=[-3.276, 3.276] * 2,
            )
            ax.plot([0, 0], [1.2, 1.8], color="orange")
            ax.plot([1.2, 1.8], [0, 0], color="orange")
            if not i:
                ax.set_title(["On track", "Other times", "Difference"][j])
            if not j:
                ax.set_ylabel(["Early", "Late", "All"][i] + " (arcsec)")
    fig.suptitle(title)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def review(name, show=False):
    survey = load(O / ("search" + name + ".json"))
    info = survey["info"]
    d = np.array(survey["offsets"])
    leads = survey["trials"]["0"]["leads"]
    out = []
    for start in range(0, len(leads), 160):
        rows = leads[start : start + 160]
        paths = np.array([d * r["rate"] + r["xy"] for r in rows])
        ds, w = collect(name, paths, info)
        for i, (r, path, data) in enumerate(zip(rows, paths, ds), start):
            psf, imgs = measure(data, path, info, w)
            a = dict(
                id=name + "_" + str(i),
                rank=r["rank"],
                psf=psf,
                rate=r["rate"],
                score=r["z"],
            )
            if show and i == 0:
                draw(
                    O / (a["id"] + ".png"),
                    imgs,
                    a["id"] + "   /   calibrated HSC warps",
                )
            out.append(a)
            print(
                a["id"],
                [
                    (
                        (
                            q["n"],
                            round(q["mag"], 2),
                            round(q["ratio"], 2),
                            round(q["dx"], 2),
                            round(q["dy"], 2),
                        )
                        if q
                        else None
                    )
                    for q in psf
                ],
                flush=True,
            )
    dump(O / ("phot" + name + ".json"), clean(out))
    return out


if __name__ == "__main__":
    for k in cmd:
        review(k, k.startswith("SE"))
