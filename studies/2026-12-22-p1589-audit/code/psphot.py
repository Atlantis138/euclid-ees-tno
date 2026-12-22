"""PS1 forced PSF filtering and flux transfer on a fixed track."""

from psfetch import *
from stack import gf, at, mad, scale
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from collections import Counter

weights = dict(g=0.45, r=1.0, i=1.0, z=0.55)


def test(tag):
    jobs = load(R / ("ps1_" + tag + ".json"))
    info = []
    bad = []
    for j in jobs:
        if "error" in j:
            bad.append([j["file"], "download"])
            continue
        h = fits.getheader(D / "requests" / j["local"])
        mid = (
            Time(h["MJD-OBS"], format="mjd", scale=h["TIMESYS"].lower()).utc.mjd
            + h["EXPTIME"] / 172800.0
        )
        info.append((j, mid))
    if not info:
        raise RuntimeError("No PS1 frames")
    times = Time([q[1] for q in info], format="mjd")
    coords = (
        eris(times.mjd, "mid")[:, :2]
        if tag == "control"
        else predict(
            [read("fit_link")["p"] if tag != "peak" else load(R / "peak.json")["p"]],
            times,
            F51,
        )[0]
    )
    rng = np.random.default_rng(par["seed"])
    phi = rng.uniform(0, 2 * np.pi, 4000)
    shifts = np.vstack(
        [
            [0, 0],
            np.sqrt(rng.uniform(25, 400, len(phi)))[:, None]
            * np.c_[np.cos(phi), np.sin(phi)],
        ]
    )
    rows = []
    YY, XX = np.mgrid[-17:18, -17:18]
    stamps = []
    data = []
    inj = []
    for (r, mid), c in zip(info, coords):
        with fits.open(D / "requests" / r["local"]) as hd:
            h = hd[0].header
            img = hd[0].data.astype("f")
            w = WCS(h).celestial
            xy = w.all_world2pix(c + shifts / scale(c), 0)
        x, y = xy[0]
        sig = np.clip(float(h.get("CHIP.SEEING", 5.0)), 3.0, 9.0) / 2.355
        good = np.isfinite(img)
        a = np.where(good, img - np.nanmedian(img), 0)

        def filt(z):
            return gf(z, sig) - gf(z, 13)

        z = filt(a)
        z[gf(good.astype("f"), sig) < 0.96] = np.nan
        vals = at(z, xy.T[::-1], order=1, cval=np.nan)
        noise = mad(vals[1:])
        if (
            not np.isfinite(vals[0] + noise)
            or noise <= 0
            or sum(np.isfinite(vals)) < 1000
        ):
            bad.append([r["file"], "masked or insufficient sky"])
            continue
        score = (vals - np.nanmedian(vals[1:])) / noise
        stamp = at(z, [YY + y, XX + x], order=1, cval=np.nan) / noise
        zp = h.get("FPA.ZP", 0)
        flux = (
            h["EXPTIME"] * 10 ** (0.4 * (zp - 24.6)) * weights[r["band"]]
            if 15 < zp < 35
            else 0.0
        )
        # Filtering is linear. Add the response of an injected Gaussian to local sky samples.
        p = np.exp(-0.5 * (XX**2 + YY**2) / sig**2)
        response = filt(p / p.sum() * flux)[17, 17] / noise
        data.append(score)
        inj.append(response)
        stamps.append(stamp)
        rows.append(
            dict(
                file=r["file"],
                band=r["band"],
                mjd=mid,
                center=c,
                xy=xy[0],
                noise=noise,
                seeing=sig * 2.355,
                zp=zp,
                score=score[0],
                response=response,
            )
        )
    save("ps1_" + tag + "_loss", bad)
    Z = np.array(data)
    w = np.array([weights[r["band"]] for r in rows])
    stamps = np.array(stamps)
    cutoff = Time("2012-01-01").mjd
    split = (
        np.array([r["mjd"] < cutoff for r in rows])
        if tag != "control"
        else np.arange(len(rows)) < len(rows) // 2
    )

    def group(sel):
        n = np.isfinite(Z[sel]).sum(0)

        def combine(vals):
            return np.nansum(np.clip(vals, -4, 4) * w[sel, None], axis=0) / np.sqrt(
                np.sum(np.isfinite(vals) * w[sel, None] ** 2, axis=0)
            )

        raw = combine(Z[sel])
        valid = (n >= 0.7 * sel.sum()) & np.isfinite(raw)
        good = np.flatnonzero(valid[1:]) + 1
        if not len(good):
            return dict(n=int(sel.sum()), missing=True)
        med, sig = np.median(raw[good]), mad(raw[good])
        z = (raw - med) / sig
        gi = good[:500]
        positive = len(
            {int(r["mjd"]) for j, r in enumerate(rows) if sel[j] and r["score"] > 0}
        )
        out = dict(
            n=int(sel.sum()),
            score=z[0],
            n_valid=len(good),
            n_blank=len(gi),
            exceed=sum(z[gi] >= z[0]),
            positive_nights=positive,
            tail=(1 + sum(z[gi] >= z[0])) / (len(gi) + 1),
            blanks=z[gi],
        )
        effects = []
        for mag in [22.0, 23.0, 24.0, 24.6, 25.0]:
            res = (
                combine(
                    Z[sel][:, gi]
                    + np.array(inj)[sel, None] * 10 ** (-0.4 * (mag - 24.6))
                )
                - med
            ) / sig
            effects.append(
                dict(
                    mag=mag, median=np.median(res), at7=sum(res >= 7), at3=sum(res >= 3)
                )
            )
        out["transfer"] = effects
        return out

    fig, axes = plt.subplots(1, 3, figsize=(8, 2.85), layout="constrained")
    out = dict(rows=rows, bad=len(bad), groups={})
    for label, sel, ax in zip(
        ["All", "Early", "Late"], [np.ones(len(rows), bool), split, ~split], axes
    ):
        if not sel.sum():
            continue
        result = group(sel)
        out["groups"][label] = result
        print(
            tag,
            label,
            {k: v for k, v in result.items() if k not in ("blanks", "transfer")},
            flush=True,
        )
        stamp = np.nansum(stamps[sel] * w[sel, None, None], axis=0) / np.sqrt(
            sum(w[sel] ** 2)
        )
        ax.imshow(
            stamp,
            cmap="gray",
            vmin=-2,
            vmax=max(5, np.nanpercentile(stamp, 99.5)),
            origin="lower",
        )
        ax.add_patch(plt.Circle((17, 17), 4, color="#ffbb49", fill=False))
        ax.set(xticks=[], yticks=[], title=f"{label} · {sel.sum()} frames")
    save("ps1_" + tag + "_test", out)
    fig.savefig(R / ("ps1_" + tag + ".png"), dpi=145)


if __name__ == "__main__":
    test(cmd[0])
