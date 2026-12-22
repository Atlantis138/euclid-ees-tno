"""Stress tests at locked post-hoc index 939 and across its original search grid."""

from fixed import *
import extension as ex
from collections import Counter


def locked():
    a = load(O / "region17.json")
    return CubicSpline([r["s"] for r in a], [r["p"] for r in a])(0.316)


def entries():
    r = {
        v["md5sum"]: v
        for tag in ["recent", "validation"]
        for v in load(O / ("jobs_" + tag + ".json"))
    }
    return [r[x] for x in load(O / "post.json")["keys"]]


def run():
    p = locked()
    v = load(O / "post.json")
    assert v["best"] == 939
    rows = entries()
    a = np.array(
        [np.load(W / ("post/" + r["md5sum"] + ".npz"))["scores"] for r in rows]
    )
    date = np.array([r["dateobs_center"][:10] for r in rows])
    band = np.array([r["ifilter"][0] for r in rows])
    group = np.array([min(2024, int(r["caldat"][:4])) for r in rows])
    usable = np.isfinite(a[:, 0, 939])
    assert usable.sum() == sum(r is not None for r in v["per_frame"])
    cut = date != "2023-09-27"
    limit = (np.abs(a[:, 0, 939]) <= 4) & usable
    out = dict(
        p=p,
        state=physical(p),
        el=elements(physical(p), t0),
        p5_res=(modern(p[:5], p[5] / K) - y)[-1],
        rejected=[rows[i]["dateobs_center"] for i in np.where(usable & ~limit)[0]],
    )
    print("locked", out, flush=True)
    fixed = a[:, :, 939]
    weights = np.array([settings["weights"][b] for b in band])

    def profile(use, kind):
        raw = a[use]
        w = weights[use, None, None]
        n = np.isfinite(raw).sum(0)
        if kind == "sign":
            z = np.nansum(np.sign(raw), axis=0) / np.sqrt(n)
        elif kind == "median":
            z = np.nanmedian(raw, axis=0) * np.sqrt(n)
        else:
            z = np.nansum(w * np.clip(raw, -kind, kind), 0) / np.sqrt(
                np.sum(w * w * np.isfinite(raw), axis=0)
            )
        z[(n < 30) | (n < np.median(n, axis=0) * 0.5)] = np.nan
        z = (z - np.nanmedian(z[1:])) / mad(z[1:])
        peak = np.nanmax(z[1:], 1)
        q = z[0, 939]
        print(kind, use.sum(), q, np.sum(peak >= q), np.nanargmax(z[0]), flush=True)
        return dict(
            score=q,
            curve=z[0],
            maximum=peak,
            exceed=np.sum(peak >= q),
            i_max=np.nanargmax(z[0]),
        )

    def one(mask):
        mask = mask & usable
        if not mask.any():
            return {}
        x = fixed[mask]
        w = weights[mask, None]
        z = np.nansum(w * np.clip(x, -4, 4), 0) / np.sqrt(
            (w * w * np.isfinite(x)).sum(0)
        )
        z = (z - np.nanmedian(z[1:])) / mad(z[1:])
        return dict(
            n=len(x), z=z[0], positive=(x[:, 0] > 0).sum(), median=np.median(x[:, 0])
        )

    out["date_removed"] = profile(cut, 4)
    out["cap2"] = profile(cut, 2)
    out["sign"] = profile(cut, "sign")
    out["median"] = profile(cut, "median")
    out["trimmed"] = one(limit)
    out["seasons"] = {str(g): one((group == g) & limit) for g in np.unique(group)}
    out["filters"] = {g: one((band == g) & limit) for g in np.unique(band)}
    out["leave_date"] = {g: one(date != g) for g in np.unique(date[usable])}
    out["leave_season"] = {}
    for g in np.unique(group):
        use = group != g
        train = ex.score([r for k, r in zip(use, rows) if k], a[use])
        ix = np.nanargmax(train[0])
        s = ex.score([r for k, r in zip(use, rows) if not k], a[~use])
        out["leave_season"][str(g)] = dict(
            train_max=train[0, ix], index=ix, held=s[0, ix], at939=s[0, 939]
        )
    print(out["seasons"], out["filters"], out["leave_season"], flush=True)
    dump(O / "robust.json", clean(out))


if __name__ == "__main__":
    run()
