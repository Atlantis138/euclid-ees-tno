"""Early visits, single common orbital profile and displaced full-profile controls."""

from earlyget import *

rng = np.random.default_rng(cfg["seed"])
shifts = np.r_[0.0, rng.uniform(5, 45, 700) * rng.choice([-1, 1], 700)]
grid = np.linspace(-3.44, 3.44, 1721)


def frame(z):
    pos = CubicSpline(np.linspace(-3.44, 3.44, 87), z["pos"])(grid)
    v = np.diff(np.array(z["offset"])[[0, -1]], axis=0)[0]
    normal = np.array([-v[1], v[0]]) / np.linalg.norm(v)
    sky = pos[None] + normal[None, None, :] * shifts[:, None, None] / [3595, 3600]
    data = np.full((3, len(shifts), len(grid)), np.nan, "f")
    log = []
    for fn in sorted((O / "early").glob(z["key"].split("_")[0] + "*")):
        m = load(fn)
        if not m.get("rows"):
            continue
        try:
            a, w, info = read(m["name"])
        except Exception as e:
            log.append(dict(tile=m["name"], error=str(e)))
            continue
        science = np.array([i["id"] == z["key"][-6:] for i in info])
        other = np.array([int(i["t"]) != int(z["r"]["mjd"]) for i in info])
        if not science.any():
            log.append(dict(tile=m["name"], loss="empty"))
            continue
        im = a[science][0]
        ref = np.full_like(im, np.nan)
        if other.any():
            wt = np.array([q["err"] ** -2 for q in info])[other, None, None]
            ref = np.nansum(a[other] * wt, axis=0) / np.sum(
                np.isfinite(a[other]) * wt, axis=0
            )
        inp = im - np.nan_to_num(ref)
        raw = [(s - np.nanmedian(s)) / mad(s) for s in [inp, im, ref]]
        xy = (
            w.all_world2pix(sky.reshape(-1, 2), 0)
            .T[::-1]
            .reshape(2, len(shifts), len(grid))
        )
        vals = np.array([at(s, xy, order=1, cval=np.nan) for s in raw])
        np.copyto(data, vals, where=np.isnan(data))
        log.append(
            dict(
                tile=m["name"],
                info=info,
                other=int(sum(other)),
                covered=np.isfinite(vals[0, 0]).sum(),
            )
        )
    return data, dict(key=z["key"], tiles=log)


def main():
    rows = load(O / "earlyplan.json")
    data, log = zip(
        *[
            frame(r)
            for r in rows
            if any((O / "early").glob(r["key"].split("_")[0] + "*"))
        ]
    )
    a = np.array(data)
    scores = a[:, 0]
    ok = np.isfinite(scores).all(0)
    j = np.sum(np.clip(scores, -6, 6), axis=0)
    if not ok.any():
        dump(
            O / "earlytest.json",
            clean(dict(log=log, status="no common coverage", grid=grid, z=a[:, :, 0])),
        )
        return
    score = (j - np.nanmedian(j[1:])) / mad(j[1:])
    gate = (
        ok
        & (np.sum(scores >= 4, axis=0) >= 2)
        & (np.sum(scores >= 3, axis=0) >= 3)
        & (score >= 7)
    )
    mx = np.nanmax(score, axis=1)
    sel = np.where(gate, score, -np.inf)
    if not ok[0].any():
        ix = 860
    elif gate[0].any():
        ix = np.argmax(sel[0])
    else:
        ix = np.nanargmax(score[0])
    tail = (1 + np.sum(mx[1:] >= mx[0])) / (1 + np.isfinite(mx[1:]).sum())
    print(
        grid[ix],
        score[0, ix],
        scores[:, 0, ix],
        tail,
        gate[0].sum(),
        np.isfinite(mx).sum(),
        flush=True,
    )
    out = dict(
        log=log,
        shifts=shifts,
        grid=grid,
        z=a[:, :, 0],
        joint=score[0],
        nominal=scores[:, 0, 860],
        coverage=ok.sum(1),
        maxima=mx,
        eligible=gate.sum(1),
        best=ix,
        tail=tail if ok[0].any() else None,
        score=score[0, ix],
        gate=gate[0, ix],
    )
    dump(O / "earlytest.json", clean(out))


if __name__ == "__main__":
    main()
