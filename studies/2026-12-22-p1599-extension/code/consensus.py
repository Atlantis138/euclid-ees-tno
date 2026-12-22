"""Descriptive coherent and rival scores, with every test held at the same position."""

from forced import *


def stack(x, w):
    a = w.reshape((-1,) + (1,) * (x.ndim - 1))
    return np.nansum(np.clip(x, -4, 4) * a, axis=0) / np.sqrt(
        np.sum(a**2 * np.isfinite(x), axis=0)
    )


def assess(st):
    rad = X**2 + Y**2 <= 7**2
    sel = rad & np.isfinite(st)

    def err(p):
        e, n, h, s, b = p
        return (
            b
            + h * np.exp(-0.5 * ((X * 0.25 + e) ** 2 + (Y * 0.25 - n) ** 2) / s**2)
            - st
        )[sel]

    q = least_squares(
        err,
        [0, 0, max(st[18, 18], 1), 0.6, 0],
        bounds=([-1.5, -1.5, 0, 0.2, -5], [1.5, 1.5, 60, 2, 5]),
    )
    return dict(
        offset_en=q.x[:2],
        height=q.x[2],
        sigma=q.x[3],
        background=q.x[4],
        rms=np.sqrt(np.mean(q.fun**2)),
    )


def evaluate(tag, view=False):
    rows = load(R / ("dec_" + tag + ".json"))
    jobs = [
        r
        for r in rows
        if r.get("diff") is not None
        and r["cal"]["n"] >= 4
        and r.get("dresponse")
        and r["dresponse"] > 0
    ]
    ex = [r["expnum"] for r in jobs]
    assert len(ex) == len(set(ex))
    dates = np.array([int(r["mid"]) for r in jobs])
    band = np.array([r["band"] for r in jobs])
    seasons = np.array(
        [
            int(Time(r["mid"], format="mjd").iso[:4])
            - int(Time(r["mid"], format="mjd").iso[5:7] == "01")
            for r in jobs
        ]
    )
    mats = [np.load(W / "meas" / f"{key}.npz") for key in ex]
    main = seasons < 2025
    out = dict(expnum=ex)
    for kind in ["raw", "diff"]:
        v = np.array([m[kind] for m in mats])
        y = np.array([m[kind + "_stamp"] for m in mats])
        a = np.array(
            [q.get("dalt" if kind == "diff" else "alt", []) for q in jobs], float
        )
        amp = np.array([q["dresponse" if kind == "diff" else "response"] for q in jobs])
        w = np.minimum(amp, 3 * np.median(amp[main]))
        high = np.isin(dates, dates[np.abs(v[:, 0]) > 4])
        cases = {
            "base": main,
            "old": seasons < 2019,
            "old-no17": (seasons < 2019) & (seasons != 2017),
            "recent": main & (seasons >= 2022),
            "red": main & (band != "g"),
            "no17": main & (seasons != 2017),
            "noHigh": main & ~high,
            "odd": main & (np.searchsorted(np.unique(dates), dates) % 2 == 1),
            "even": main & (np.searchsorted(np.unique(dates), dates) % 2 == 0),
        }
        cases.update({str(s): seasons == s for s in np.unique(seasons)})
        cases.update({b: main & (band == b) for b in "griz"})
        rng = np.random.default_rng(config["seed"])
        arr = {}
        for name, use in cases.items():
            if not use.any():
                continue
            z = stack(v[use], w[use])
            ok = (np.isfinite(v[use]).sum(0) >= 0.7 * use.sum()) & np.isfinite(z)
            ok[0] = False
            if ok.sum() < 100:
                continue
            med = np.median(z[ok])
            sd = mad(z[ok])
            score = (z - med) / sd
            days, rid = np.unique(dates[use], return_inverse=True)
            signs = rng.choice([-1, 1], size=(10000, len(days)))
            vec = (
                np.clip(v[use, 0], -4, 4)
                - np.nanmedian(np.clip(v[use, 1:], -4, 4), axis=1)
            ) * w[use]
            trial = signs @ np.bincount(rid, weights=vec)
            st = (stack(y[use], w[use]) - med) / sd
            q = dict(
                n=use.sum(),
                ndays=len(days),
                pos=np.sum(v[use, 0] > 0),
                score=score[0],
                median=med,
                sd=sd,
                exceed=np.sum(z[ok] >= z[0]),
                blank_max=score[ok].max(),
                nblank=ok.sum(),
                tail=(1 + np.sum(z[ok] >= z[0])) / (1 + ok.sum()),
                sign_tail=(1 + np.sum(trial >= vec.sum() - 1.0e-10)) / 10001,
                shape=assess(st),
            )
            if a.size:
                q.update(
                    alt=(stack(a[use], w[use]) - med) / sd,
                    alt_n=np.isfinite(a[use]).sum(0),
                )
                take = use & np.isfinite(a).all(1)
                if take.any():
                    zz = stack(v[take], w[take])
                    aa = stack(a[take], w[take])
                    q.update(
                        common_n=take.sum(),
                        common_scores=(np.r_[zz[0], aa] - np.nanmedian(zz[1:]))
                        / mad(zz[1:]),
                    )
            if name == "base":
                drop = []
                for d in days:
                    keep = use & (dates != d)
                    if not keep.any():
                        continue
                    b = stack(v[keep], w[keep])
                    valid = np.isfinite(v[keep]).sum(0) >= 0.7 * keep.sum()
                    valid[0] = False
                    drop.append(
                        [int(d), (b[0] - np.nanmedian(b[valid])) / mad(b[valid])]
                    )
                q["omit_date"] = drop
            arr[name] = q
            print(
                kind,
                name,
                q["n"],
                q["pos"],
                np.round(
                    [
                        q["score"],
                        *q["shape"]["offset_en"],
                        q["shape"]["sigma"],
                        q["tail"],
                        q["sign_tail"],
                    ],
                    4,
                ),
                flush=True,
            )
            if name in ["old", "2022", "2023", "2024", "base"]:
                np.save(W / (tag + kind + name + ".npy"), st)
        out[kind] = arr
    save("stats_" + tag, clean(out))


if __name__ == "__main__":
    evaluate(cmd[0])
