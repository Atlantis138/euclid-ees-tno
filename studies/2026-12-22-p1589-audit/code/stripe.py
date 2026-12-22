"""Fixed, retrospective DECAM photometry at the parallax epoch."""

from difference import *
from itertools import groupby
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def maps(jobs):
    out = []
    stars = catalogue(False)
    for r in jobs:
        b = r["ifilter"][0]
        key = "templates/P5_" + b + ".fits"
        try:
            f = query(
                key,
                "https://www.legacysurvey.org/viewer/fits-cutout",
                params=dict(
                    ra="12.9086",
                    dec="6.4245",
                    layer="ls-dr10",
                    pixscale=0.262,
                    bands=b,
                    size=820,
                ),
                timeout=70,
                attempts=3,
            )
            with fits.open(f) as hd:
                assert np.nanstd(hd[0].data) > 0
            out += process((r, dict(key=key), stars))
        except Exception as e:
            out.append(dict(id=r["md5sum"], error=str(e)[:120]))
        print(len(out), out[-1].get("error", "ok"), flush=True)
        save("maps_stripe", out)
    return out


def test(ctrl):
    jobs = [
        dict(r, group=int(i >= 3))
        for i, r in enumerate(read("aux_jobs")["control" if ctrl else "target"][:22])
    ]
    rows = load(R / "maps_control.json") if ctrl else maps(jobs)
    assert [r["md5sum"] for r in jobs] == [r["id"] for r in rows]
    rng = np.random.default_rng(par["seed"])
    phi = rng.uniform(0, 2 * np.pi, 5000)
    shifts = np.vstack(
        [
            [0, 0],
            np.sqrt(rng.uniform(25, 2500, len(phi)))[:, None]
            * np.c_[np.cos(phi), np.sin(phi)],
        ]
    )
    scores = []
    info = []
    stamps = []
    yy, xx = np.mgrid[-18:19, -18:19]
    for j, r in zip(jobs, rows):
        if "response" not in r:
            continue
        pos = (
            np.array(j["sky"])
            if ctrl
            else track(Time([r["mjd"]], format="mjd"), W84)(read("fit_link")["p"])[0]
        )
        w = WCS(fits.getheader(D / "requests" / r["template"])).celestial
        xy = w.all_world2pix(pos + shifts / scale(pos), 0)
        z = np.load(D / "maps" / r["path"])["z"]
        vals = at(z, xy.T[::-1], order=1, cval=np.nan)
        if not np.isfinite(vals[0]):
            continue
        scores.append(vals)
        stamps.append(at(z, [yy + xy[0, 1], xx + xy[0, 0]], order=1, cval=np.nan))
        info.append(
            dict(
                id=r["id"],
                band=r["band"],
                value=vals[0],
                response=r["response"],
                pos=pos,
                mjd=r["mjd"],
            )
        )
    Z = np.array(scores)
    w = np.array([r["response"] for r in info])
    w = np.minimum(w, 3 * np.median(w))
    masks = {
        b: np.array([r["band"] in b for r in info])
        for b in ["rgz", "r", "gz", "g", "z"]
    }
    good = np.logical_and.reduce(
        [np.isfinite(Z[sel]).sum(0) >= 0.7 * sel.sum() for sel in masks.values()]
    )
    ind = np.flatnonzero(good[1:])[:500] + 1
    out = dict(rows=info, shifts=shifts[ind], groups={})
    fig, axes = plt.subplots(1, 5, figsize=(11, 2.5), layout="constrained")
    for (label, sel), ax in zip(masks.items(), axes):
        if not sel.sum() or not len(ind):
            continue
        a = Z[sel]
        raw = np.nansum(np.clip(a, -4, 4) * w[sel, None], axis=0) / np.sqrt(
            np.sum(w[sel, None] ** 2 * np.isfinite(a), axis=0)
        )
        z = (raw - np.nanmedian(raw[ind])) / mad(raw[ind])
        exceed = sum(z[ind] >= z[0])
        out["groups"][label] = dict(
            n=int(sel.sum()),
            score=z[0],
            higher=exceed,
            tail=(exceed + 1) / (len(ind) + 1),
            blank=z[ind],
        )
        print(ctrl, label, sel.sum(), len(ind), z[0], exceed, flush=True)
        cut = np.array(stamps)[sel]
        a = np.nansum(np.clip(cut, -4, 4) * w[sel, None, None], axis=0) / np.sqrt(
            np.sum(np.isfinite(cut) * w[sel, None, None] ** 2, axis=0)
        )
        ax.imshow(a, cmap="gray", vmin=-2, vmax=6, origin="lower")
        ax.add_patch(plt.Circle((18, 18), 4, color="#ffb344", fill=False))
        ax.set(xticks=[], yticks=[], title=f"{label} · {sel.sum()} frames")
    tag = "stripe_" + ("control" if ctrl else "target")
    save(tag, out)
    fig.savefig(R / (tag + ".png"), dpi=145)
    if ctrl:
        assert out["groups"]["rgz"]["score"] > 4


if __name__ == "__main__":
    test(True)
    test(False)
