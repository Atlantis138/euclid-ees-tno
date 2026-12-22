from coincidence import *


def patch(im, w, sky, factor=1):
    xy = w.all_world2pix([sky], 0)[0]
    x, y = xy
    out = at(im, [y + Y, x + X], order=1, cval=np.nan)
    if np.isfinite(out).sum() < 300:
        return None
    out -= np.nanmedian(out)
    r = fitpsf(out)
    if r:
        r["pos"] = w.all_pix2world([xy + [r["dx"], r["dy"]]], 0)[0]
        r["offset"] = [r["dx"] * factor, r["dy"] * factor]
        if factor != pix:
            r.pop("mag")
    return out / mad(out), r


def hsc(k, sky):
    path = W / ("warp/" + k + ".tar")
    if not path.is_file():
        return
    with tarfile.open(path) as tar:
        for m in tar:
            if not m.name.endswith(".fits"):
                continue
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as hd:
                a = hd[1].data.astype("f")
                a[hd[2].data & 6047 != 0] = np.nan
                p = patch(a, WCS(hd[1].header), sky, pix)
                if p:
                    yield p


def des(q, sky):
    for fn in q.get("files", []):
        with fits.open(W / fn) as hd:
            h = hd[1].header
            w = WCS(h).celestial
            x, y = w.all_world2pix([sky], 0)[0]
            if min(x, y, h["NAXIS1"] - x, h["NAXIS2"] - y) < 22:
                continue
            p = patch(hd[1].data, w, sky, 0.263)
            if p:
                return p


def plot():
    z, old, t, obs = positions()
    batches = [next(hsc(z["key"] + "p1", obs[0]))] + [
        des(q, s) for q, s in zip(old, obs[1:])
    ]
    output = []
    fig, ax = plt.subplots(3, 4, figsize=(10, 7.6), layout="constrained")
    for i, (a, r) in enumerate(batches):
        item = dict(mjd=t[i], predicted=obs[i], fit=r, comparisons=[])
        label = ["HSC Aug 27 R2", "DES Aug 22 i", "DES Aug 28 r", "DES Aug 28 g"][i]
        for j, b in enumerate(["on", "G", "Z"]):
            det = r
            if j:
                fixed = list(hsc("bg%d" % min(i, 2) + b, obs[i]))
                ax[j, i].axis("off")
                if not fixed:
                    ax[j, i].set_title("No reference " + b)
                    continue
                a = np.nanmean([v[0] for v in fixed], axis=0) * np.sqrt(len(fixed))
                det = fitpsf(a)
                if det:
                    det.pop("mag")
                item["comparisons"].append(dict(band=b, n=len(fixed), fit=det))
            ax[j, i].imshow(a, origin="lower", cmap="gray", vmin=-2.5, vmax=4)
            ax[j, i].plot([19, 19], [26, 30], color="orange")
            ax[j, i].plot([26, 30], [19, 19], color="orange")
            ax[j, i].axis("off")
            ax[j, i].set_title(label if j == 0 else "Other epochs " + b)
            if det:
                print(
                    i,
                    b,
                    np.round(
                        [
                            det["dx"],
                            det["dy"],
                            det["peak"] / det["noise"],
                            det["width"],
                        ],
                        2,
                    ),
                    flush=True,
                )
        output.append(item)
    fig.suptitle("2017 diagnostic   /   Fixed sky at the proposed position, s = −0.868")
    fig.savefig(O / "coincidence.png", dpi=124)
    dump(O / "coincidence.json", clean(output))


if __name__ == "__main__":
    plot()
