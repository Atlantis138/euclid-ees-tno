"""Fixed and separately pre-registered whole-ellipse tests."""

from predict import *


def test(name, minimum=5):
    ctrl = name == "SEG"
    a, w, info = read(name)
    cal(a, info)
    gr = groups(info)
    n = len(info)
    pred = load(O / "prediction.json")
    f = pred["noP5"][0]
    b, d = motion(w, info, None if ctrl else f["p"])
    ax = np.array(f["axes"])
    vec = np.array(f["vec"])
    if ctrl:
        ax[1] = 5.0
    # Local east/north to [x, y] including tract rotation
    sky = w.all_pix2world([b], 0)[0]
    basis = (
        w.all_world2pix(
            sky + np.diag([1 / (3600 * np.cos(sky[1] * np.pi / 180)), 1 / 3600]), 0
        )
        - b
    )
    rx, ry = (
        np.mgrid[
            -np.floor(ax[0] / pix) : np.floor(ax[0] / pix) + 1,
            -np.floor(ax[1] / pix) : np.floor(ax[1] / pix) + 1,
        ]
        * pix
    )
    points = np.c_[rx.ravel(), ry.ravel()]
    points = points[np.sum((points / ax) ** 2, 1) <= 1]
    dx = points @ vec.T @ basis
    z, norm, counts = stack(a, d, gr, 1)

    def eval_pt(pt):
        v = sample(a, pt + d)
        return dict(
            xy=pt,
            v=v,
            z=empirical(v, gr, norm),
            count=(np.isfinite(v) & gr).sum(axis=1),
        )

    # Exact subpixel shifts of the frozen origin at every trial, no rate fit.
    def stats(arr):
        sh = arr.shape[:-1]
        raw = np.stack(
            [
                at(im, (arr + off).reshape(-1, 2).T[::-1], order=1, cval=np.nan)
                for im, off in zip(a, d)
            ]
        )
        valid = np.isfinite(raw)
        count = gr.astype("f") @ valid.astype("f")
        values = (
            gr.astype("f") @ np.nan_to_num(raw) / np.sqrt(count) - norm[:, 0, None]
        ) / norm[:, 1, None]
        eligible = (count[0] >= minimum) & (count[1] >= 2) & (count[2] >= 2)
        ok = (
            eligible
            & (values[1:].min(0) >= 3)
            & (2 * np.sum(raw > 0, axis=0) > count[0])
        )
        return [u.reshape(sh) for u in (values[0], eligible, ok)]

    def window(shift):
        xyz = shift[:, None, :] + dx[None]
        score, eligible, ok = stats(xyz)
        return (
            np.max(np.where(ok, score, -1e6), 1),
            np.any(eligible, axis=1),
            np.nanmax(np.where(eligible, score, np.nan), 1),
        )

    rng = np.random.default_rng(cfg["seed"])
    L = 16 if ctrl else 120
    offsets = rng.uniform(-L, L, (12000, 2))
    offsets = offsets[
        (np.abs(offsets @ vec[:, 0]) >= 5) & (np.linalg.norm(offsets, axis=1) <= L)
    ]
    centers = b + offsets @ basis
    inside = np.all(
        (centers + dx.min(0) > 1)
        & (centers + dx.max(0) < np.array(a.shape[:0:-1]) - 1),
        1,
    )
    centers = centers[inside][: 1200 if minimum == 5 else 1800]
    s0, ok0, gate0 = stats(b + dx)
    ix = (
        np.argmax(np.where(gate0, s0, -1e6))
        if minimum == 5 and gate0.any()
        else np.nanargmax(np.where(ok0, s0, np.nan))
    )
    winner = eval_pt(b + dx[ix])
    winner.update(
        offset=points[ix] @ vec.T,
        gate=bool(gate0[ix]),
        rho=np.linalg.norm(points[ix] / ax),
    )
    blank, eligible, _ = stats(centers)
    fixed = eval_pt(b)
    off = np.vstack([np.array(window(c)).T for c in np.array_split(centers, 30)])

    def summary(x, valid, q):
        good = x[valid.astype(bool)]
        ex = (good >= q).sum()
        return dict(
            available=len(good),
            extreme=ex,
            tail=(ex + 1) / (1 + len(good)),
            empty=int(sum(good == -1e6)),
        )

    fixed["comparison"] = summary(blank, eligible, fixed["z"][0])
    winner["comparison"] = summary(off[:, 0], off[:, 1], winner["z"][0])
    winner["unrestricted"] = summary(off[:, 2], off[:, 1], winner["z"][0])
    out = dict(
        name=name,
        info=info,
        center=b,
        delta=d,
        fixed=fixed,
        window=winner,
        scanned=len(dx),
        covered=ok0.sum(),
        norm=norm,
        positions=centers,
        off=off,
        off_fixed=blank,
    )
    if not ctrl:
        bp, dp = motion(w, info, pred["withP5"][0]["p"])
        v = sample(a, bp + dp)
        out["conditional"] = dict(xy=bp, z=empirical(v, gr, norm), v=v)
    print(
        name,
        "fixed",
        fixed["z"],
        fixed["comparison"],
        "window",
        winner["z"],
        winner["offset"],
        winner["comparison"],
        winner["unrestricted"],
        flush=True,
    )
    dump(O / (("window" if minimum == 5 else "relaxed") + name + ".json"), clean(out))


if __name__ == "__main__":
    for k in cmd:
        test(k.replace("4", ""), 4 if "4" in k else 5)
