"""Post-hoc images, date influence and cross-season predictions at the frozen peak."""

from peak import *
from difference import *
from itertools import groupby
from scipy.optimize import least_squares
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

Y, X = np.mgrid[-23:24, -23:24]


def measure(x, radius=6):
    core = np.hypot(X, Y) < radius

    def loss(p):
        a, x0, y0, r, b = p
        return (a * np.exp(-0.5 * ((X - x0) ** 2 + (Y - y0) ** 2) / r**2) + b - x)[core]

    p = least_squares(
        loss,
        [max(1, x[23, 23]), 0, 0, 2, 0],
        bounds=([0, -4, -4, 0.65, -6], [50, 4, 4, 6, 6]),
    ).x
    return dict(
        amp=p[0],
        east=-p[1] * 0.262,
        north=p[2] * 0.262,
        offset=np.linalg.norm(p[1:3]) * 0.262,
        fwhm=p[3] * 0.262 * 2.355,
        background=p[4],
    )


def one(r, c):
    with fits.open(D / "requests" / r["template"]) as hd:
        w = WCS(hd[0].header).celestial
        xy = w.all_world2pix([c], 0)[0]
        sky = hd[0].data.squeeze().astype("f")
    z = np.load(D / "maps" / r["path"])["z"]
    pos = [xy[1] + Y, xy[0] + X]

    def cut(img):
        return at(img, pos, order=1, cval=np.nan)

    stamp = cut(z)
    if not np.isfinite(stamp[23, 23]):
        return None
    # Evaluate fitted static component on the same grid. Edge pixels have smaller support.
    sky = np.nan_to_num(sky - np.nanmedian(sky))
    sig = r["sig"]
    b = gf(sky, 14.0)
    base = gf(sky, sig)
    layers = [
        base - b,
        gf(sky, 1.43 * sig) - b,
        gf(sky, 2 * sig) - b,
        *np.gradient(base),
    ]
    model = cut(sum(m * k for m, k in zip(layers, r["kernel"]))) / r["noise"]
    return np.array([stamp, model, stamp + model])


def combine(cuts, weights, clip=True):
    a = np.clip(cuts, -4, 4) if clip else cuts
    return np.nansum(a * weights[:, None, None], axis=0) / np.sqrt(
        np.sum(np.isfinite(a) * weights[:, None, None] ** 2, axis=0)
    )


def predict_seasons(info):
    d = np.load(R / "surface.npz")
    seasons = d["season"]
    out = []
    for m in range(3):
        # Aggregate normalized seasons using their central effective weights.
        weights = np.array(
            [
                (
                    np.sqrt(sum(a["weight"] ** 2 for a in info if a["group"] == j))
                    if j != m
                    else 0.0
                )
                for j in range(3)
            ]
        )
        score = (seasons * weights[:, None, None]).sum(0) / np.linalg.norm(weights)
        i, j = np.unravel_index(
            np.argmax(np.where(d["valid"], score, -999)), score.shape
        )
        out.append(
            dict(
                omitted=m,
                s=d["s"][j],
                t=d["t"][i],
                train=score[i, j],
                test=seasons[m, i, j],
            )
        )
    return out


def check(ctrl):
    tag = "control" if ctrl else "target"
    rows = load(R / ("maps_" + tag + ".json"))
    jobs = {r["md5sum"]: r for r in sample_rows(ctrl)}
    result = load(R / ("recover_" + tag + ".json"))
    cap = result["cap"]
    cal = result["normalization"]
    p = peak()
    info = []
    maps = []
    for key, sub in groupby(rows, key=lambda r: r["id"]):
        for r in sub:
            if "response" not in r:
                continue
            c = (
                np.array(jobs[key]["sky"])
                if ctrl
                else track(Time([r["mjd"]], format="mjd"), W84)(p)[0]
            )
            draw = one(r, c)
            if draw is None:
                continue
            z, model, raw = draw[:, 23, 23]
            maps.append(draw)
            info.append(
                dict(
                    id=key,
                    mjd=r["mjd"],
                    pos=c,
                    group=r["group"],
                    band=r["band"],
                    fwhm=r["sig"] * 0.262 * 2.355,
                    weight=min(r["response"], cap),
                    response=r["response"],
                    value=z,
                    model=model,
                    reconstructed=raw,
                )
            )
            break
    w = np.array([r["weight"] for r in info])
    day = np.array([int(r["mjd"]) for r in info])
    arr = np.array(maps)
    g = np.array([r["group"] for r in info])
    b = np.array([r["band"] for r in info])
    q = np.array([r["response"] for r in info])

    def value(a):
        return (a - cal[0]) / cal[1]

    def score(sel):
        return np.sum(np.clip(arr[sel, 0, 23, 23], -4, 4) * w[sel]) / np.linalg.norm(
            w[sel]
        )

    def group(sel):
        st = combine(arr[sel, 0], w[sel])
        v = score(sel)
        return dict(
            n=sum(sel),
            dates=len(np.unique(day[sel])),
            z=v,
            unclipped=combine(arr[sel, 0], w[sel], False)[23, 23],
            center=measure(st),
            predicted_width=np.average(
                [r["fwhm"] for r, f in zip(info, sel) if f], weights=w[sel] ** 2
            )
            * np.sqrt(2),
            raw=combine(arr[sel, 2], w[sel])[23, 23],
            model=combine(arr[sel, 1], w[sel])[23, 23],
            proxy_mag=(
                24.6 - 2.5 * np.log10(v * np.linalg.norm(w[sel]) / (q[sel] @ w[sel]))
                if v > 0
                else None
            ),
        )

    groups = {"All": w > 0}
    if not ctrl:
        groups.update({"2022": g == 0, "2023–Jan 24": g == 1, "Oct 24–Jan 25": g == 2})
    out = dict(rows=info, groups={}, date_omission=[], bands={}, parity=[])
    fig, axes = plt.subplots(
        3,
        len(groups),
        figsize=(3 * len(groups) + 0.5, 9.0),
        squeeze=False,
        layout="constrained",
    )
    for i, (label, sel) in enumerate(groups.items()):
        out["groups"][label] = group(sel)
        for j, (k, name) in enumerate(
            [(2, "Science*"), (1, "Static model"), (0, "Residual")]
        ):
            ax = axes[j, i]
            z = combine(arr[sel, k], w[sel])
            ax.imshow(z, cmap="gray", vmin=-3, vmax=7, origin="lower")
            ax.add_patch(plt.Circle((23, 23), 4.0, color="#f8b34f", fill=False, lw=1.0))
            ax.plot([2, 2 + 2 / 0.262], [3, 3], color="white", lw=2.0)
            ax.set(xticks=[], yticks=[])
            if i == 0:
                ax.set_ylabel(name, fontsize=12)
            if j == 0:
                ax.set_title(f"{label} · {sel.sum()}")
    total = value(score(w > 0))
    assert abs(total - result["center" if ctrl else "best"]["z"]) < 0.01
    for d in np.unique(day):
        if sum(day != d):
            out["date_omission"].append(
                dict(
                    mjd=d,
                    n=sum(day == d),
                    removed_score=value(score(day != d)),
                    drop=total - value(score(day != d)),
                )
            )
    for j in np.unique(b):
        out["bands"][j] = group(b == j)
    for j in range(2):
        sel = np.searchsorted(np.unique(day), day) % 2 == j
        if sel.any():
            out["parity"].append(group(sel))
    if not ctrl:
        out["leave_season"] = predict_seasons(info)
    out["score"] = total
    print(tag, out["groups"]["All"], out.get("leave_season"), flush=True)
    save("stamps_" + tag, out)
    fig.savefig(R / ("stamps_" + tag + ".png"), dpi=145)
    if ctrl:
        assert out["groups"]["All"]["center"]["offset"] < 0.5


if __name__ == "__main__":
    check(True)
    check(False)
