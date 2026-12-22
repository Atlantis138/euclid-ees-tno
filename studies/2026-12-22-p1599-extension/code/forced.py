"""Unoptimized forced scores for several facilities. All offsets are east, north."""

from shared import *
from scipy.ndimage import gaussian_filter as gf, map_coordinates as at
from scipy.stats import median_abs_deviation


def mad(z):
    return 1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z)))


rng = np.random.default_rng(config["seed"])
phi = rng.uniform(0, np.pi * 2, 4000)
sh = np.vstack(
    (
        [0, 0],
        np.sqrt(rng.uniform(25, 400, len(phi)))[:, None]
        * np.c_[np.cos(phi), np.sin(phi)],
    )
)
Y, X = np.mgrid[-18:19, -18:19]
grid = np.c_[-X.ravel(), Y.ravel()] * 0.25


def xy(w, c, shifts):
    return w.all_world2pix(
        c + shifts / np.array([3600 * np.cos(np.deg2rad(c[1])), 3600]), 0
    )


def eval_one(img, w, c, alt, sig, expected, mask=None):
    v = np.isfinite(img)
    if mask is not None:
        v &= mask
    a = np.where(v, img - np.nanmedian(img[v]), 0)

    def filt(a):
        return gf(a, sig) - gf(a, 13)

    z = filt(a)
    z[gf(v.astype("f"), sig) < 0.96] = np.nan
    b = xy(w, c, sh)

    def sample(x):
        return at(z, x.T[::-1], order=1, cval=np.nan)

    v = sample(b)
    if not np.isfinite(v[0]):
        return "no valid central kernel"
    if np.isfinite(v[1:]).sum() < 1000:
        return "insufficient sky"
    sd = mad(v[1:])
    if not sd > 0:
        return "zero scatter"
    sky = np.nanmedian(v[1:])
    center = b[0]
    stamp = (sample(xy(w, c, grid)).reshape(X.shape) - sky) / sd
    values = (v - sky) / sd
    p = np.exp(-0.5 * (X**2 + Y**2) / sig**2)
    response = filt(p / p.sum() * expected)[18, 18] / sd
    alts = (sample(w.all_world2pix(np.array(alt), 0)) - sky) / sd if len(alt) else []
    return (
        dict(noise=sd, score=values[0], response=response, xy=center, alt=alts),
        values,
        stamp,
    )


def combine(arr):
    return np.nansum(np.clip(arr, -4, 4), axis=0) / np.sqrt(np.isfinite(arr).sum(0))


def summary(arr, im, control=False):
    if len(arr) == 0:
        return {"n": 0}, None
    s = combine(arr)
    ok = np.isfinite(s) & (np.isfinite(arr).sum(0) >= 0.7 * len(arr))
    ok[0] = False
    w = s[ok]
    if not len(w) or not mad(w) > 0:
        return {"n": len(arr), "error": "scatter"}, None
    med = np.median(w)
    sd = mad(w)
    y = (s - med) / sd
    stamp = np.nanmean(im, axis=0) if control else combine(im)
    near = np.where(X**2 + Y**2 <= 5**2, stamp, -np.inf)
    i, j = np.unravel_index(np.nanargmax(near), X.shape)
    r = dict(
        n=len(arr),
        score=y[0],
        nblank=len(w),
        exceed=np.sum(w >= s[0]),
        tail=(1 + np.sum(w >= s[0])) / (1 + len(w)),
        median=med,
        sd=sd,
        peak_en=[-X[i, j] * 0.25, Y[i, j] * 0.25],
        peak_distance=np.hypot(X[i, j], Y[i, j]) * 0.25,
        positive=np.sum(arr[:, 0] > 0),
    )
    return r, (stamp, ok)


def run_test(tag, rows, vals, ims, bad, split, control=False):
    vals, ims = np.array(vals), np.array(ims)
    red = np.array([r["band"] in "riz" for r in rows])
    groups = {"red": red, "early": red & split, "late": red & ~split}
    season = np.array(
        [
            int(Time(r["mid"], format="mjd").iso[:4])
            - int(Time(r["mid"], format="mjd").iso[5:7] == "01")
            for r in rows
        ]
    )
    groups.update({str(y): red & (season == y) for y in sorted(set(season))})
    groups.update({b: np.array([r["band"] == b for r in rows]) for b in "grizy"})
    out = dict(rows=rows, loss=bad, groups={})
    masks = []
    stamps = {}
    for k, idx in groups.items():
        s, extra = summary(vals[idx], ims[idx], control)
        out["groups"][k] = s
        if extra is None:
            continue
        a, ok = extra
        if k in ["red", "early", "late"]:
            masks.append(ok)
            stamps[k] = a
            alt = np.array([r["alt"] for r in rows])[idx]
            if alt.size:
                s["alternative_scores"] = (combine(alt) - s["median"]) / s["sd"]
                s["alternative_n"] = np.isfinite(alt).sum(0)
        print(
            tag,
            k,
            s["n"],
            np.round([s["score"], s["tail"], s["peak_distance"]], 4),
            flush=True,
        )
    if len(masks) == 3:
        ids = np.flatnonzero(np.all(masks, axis=0))[:500]
        resp = np.array([r["response"] for r in rows])
        injections = []
        for mag in [22.0, 23.0, 24.0, 24.655, 25.155]:
            sims = []
            for k in ["red", "early", "late"]:
                ix = groups[k]
                q = out["groups"][k]
                arr = vals[ix][:, ids] + resp[ix, None] * 10 ** (-0.4 * (mag - 24.655))
                sims.append((combine(arr) - q["median"]) / q["sd"])
            fail = np.array(sims) < np.array([7, 3, 3])[:, None]
            loss = np.argmax(np.vstack((fail, np.ones(len(ids)))), axis=0)
            counts = np.bincount(loss, minlength=4)
            injections.append(
                dict(
                    mag=mag,
                    median=np.median(sims, axis=1),
                    fail_joint_early_late_pass=counts,
                    first_loss_or_pass=loss,
                )
            )
            print(mag, np.median(sims, axis=1), counts, flush=True)
        out.update(injections=injections, translations=ids)
    save(tag, clean(out))
    np.savez_compressed(W / (tag + ".npz"), **stamps, values=vals, ims=ims)
    return out


def plot(tag, inst):
    data = np.load(W / (tag + ".npz"))
    out = load(R / (tag + ".json"))
    fig, axs = plt.subplots(1, 3, figsize=(9, 3.25), layout="constrained")
    for ax, k in zip(axs, ["red", "early", "late"]):
        if k not in data:
            continue
        a = data[k]
        s = out["groups"][k]
        ax.imshow(
            a,
            origin="lower",
            cmap="gray",
            vmin=-2 * mad(a),
            vmax=max(4 * mad(a), np.nanpercentile(a, 99.8)),
        )
        ax.set(
            xticks=[],
            yticks=[],
            title=f"{k.title()}    n = {s['n']}    score {s['score']:.2f}",
        )
        ax.plot([18, 18], [24, 28], color="#ffbc3d")
        ax.plot([8, 12], [18, 18], color="#ffbc3d")
    fig.suptitle(
        inst + "    /    Fixed track    ·    9.25 arcsec    ·    North up, east left"
    )
    fig.savefig(R / (tag + ".png"), dpi=150)
