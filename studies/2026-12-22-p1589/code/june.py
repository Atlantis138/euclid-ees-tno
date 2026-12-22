"""Post-hoc static sky checks at the two recorded ancillary June maxima."""

from extension import *
from scipy.optimize import least_squares
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

Y, X = np.mgrid[-33:34, -33:34] * 0.2


def cut(w, img, c):
    x, y = w.all_world2pix(c[0] + X / scale(c)[0], c[1] + Y / 3600, 0, quiet=True)
    a = at(img.astype("f"), [y, x], order=1, cval=np.nan)
    if not np.isfinite(a[33, 33]) or not mad(a) > 0:
        return None
    return (a - np.nanmedian(a)) / mad(a)


def reference(label, c):
    errors = []
    for layer, band in [
        ("ls-dr10", "r"),
        ("ls-dr9", "r"),
        ("ls-dr10", "g"),
        ("ls-dr9", "z"),
    ]:
        try:
            f = fetch(
                "legacy/" + label + layer + band + ".fits",
                "https://www.legacysurvey.org/viewer/fits-cutout",
                params=dict(
                    ra="%.7f" % c[0],
                    dec="%.7f" % c[1],
                    layer=layer,
                    pixscale=0.262,
                    bands=band,
                    size=76,
                ),
                timeout=22,
                attempts=2,
            )
            with fits.open(f) as hd:
                img = cut(WCS(hd[0].header).celestial, hd[0].data.squeeze(), c)
            if img is not None:
                return img, dict(layer=layer, band=band, errors=errors)
            errors.append("invalid centre")
        except Exception as e:
            errors.append(str(e)[:120])
    return None, dict(errors=errors)


def analyze(label, R, positions, axes):
    c = np.mean(positions, 0)
    offsets = (positions - c) * scale(c)
    out = dict(center=c, offsets=offsets, frames=[])

    def stamp(ax, m, pos):
        ax.set(xticks=[], yticks=[])
        if m is None:
            ax.text(0.5, 0.5, "Unavailable", ha="center", va="center")
            return None
        ax.imshow(
            m,
            cmap="gray",
            origin="lower",
            vmin=-2,
            vmax=max(4, np.nanpercentile(m, 99.8)),
            extent=(-6.7, 6.7, -6.7, 6.7),
        )
        ax.add_patch(plt.Circle(pos, 1.0, color="#f4b343", lw=1.1, fill=False))
        ok = (X**2 + Y**2 < 2.3**2) & np.isfinite(m)
        if ok.sum() < 35:
            return None

        def res(p):
            x, y, amp, sig, bg = p
            return (
                m - bg - amp * np.exp(-0.5 * ((X - x) ** 2 + (Y - y) ** 2) / sig**2)
            )[ok]

        return least_squares(
            res,
            [0, 0, 4, 0.55, 0],
            bounds=([-2, -2, 0, 0.25, -10], [2, 2, 1000, 1.5, 10]),
            loss="soft_l1",
        ).x

    for r, axis, pos in zip(R, axes, offsets):
        img = None
        for path in r["files"]:
            with fits.open(W / path) as hd:
                img = cut(WCS(hd[1].header).celestial, hd[1].data, c)
            if img is not None:
                break
        out["frames"].append(stamp(axis, img, pos))
    ref, info = reference(label, c)
    out["reference"] = info
    out["ref_fit"] = stamp(axes[-1], ref, [0, 0])
    axes[-1].set_title(
        info.get("layer", "Legacy") + " " + info.get("band", ""), fontsize=10
    )
    axes[0].set_ylabel(label)
    print(label, c, offsets[-1] - offsets[0], out["frames"], out["ref_fit"], flush=True)
    return out


if __name__ == "__main__":
    fig, ax = plt.subplots(3, 5, figsize=(12.4, 7.5), layout="constrained")
    for k in range(4):
        ax[0, k].set_title("Exposure " + str(k + 1))
    ctrl = load(O / "aux_jobs.json")["control"]
    ctrl = [r for r in ctrl if r["ifilter"][0] == "z"][:4]
    out = {"control": analyze("SE106", ctrl, np.array([r["sky"] for r in ctrl]), ax[0])}
    R = load(O / "jobs_late.json")
    Z = np.array([np.load(W / ("sample/" + r["md5sum"] + ".npz"))["scores"] for r in R])
    n = np.isfinite(Z).sum(0)
    z = np.nansum(np.clip(Z, -4, 4), axis=0) / np.sqrt(n)
    z[n < 3] = np.nan
    z = (z - np.nanmedian(z[1:])) / mad(z[1:])
    maxima = np.nanmax(z[1:], axis=1)
    out["maxima"] = np.where(np.isfinite(maxima), maxima, -999)
    for i, axes in zip([153, 813], ax[1:]):
        p = CubicSpline(s, params, axis=0)(grid[i])
        sky = track(Time([r["mjd"] for r in R], format="mjd"), W84)(p)
        item = analyze("s = %.3f" % grid[i], R, sky, axes)
        item.update(
            exceed=int(sum(maxima >= z[0, i])),
            valid=int(np.isfinite(maxima).sum()),
            per_frame=Z[:, 0, i],
            peak=z[0, i],
        )
        out[str(i)] = item
    dump(O / "june.json", out)
    fig.savefig(O / "june.png", dpi=135)
