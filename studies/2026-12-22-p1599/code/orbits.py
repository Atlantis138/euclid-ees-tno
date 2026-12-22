"""Conditional solutions, sensitivities and independent predictions. The point in 2017 is selected."""

from coincidence import *


def early_groups(use17=True, floor=0.08):
    ps = load(O / "photT+0.json")[69]["psf"]
    _, fn, pos, _ = context("T+0", ps)
    groups = [(fn, pos, floor)]
    if use17:
        z = load(O / "coincidence.json")[0]
        groups.append(
            (track(Time([z["mjd"]], format="mjd")), np.array([z["fit"]["pos"]]), floor)
        )
    return groups


def annotate(f, gr):
    cov6 = np.array(f["cov"])
    p = f["p"]
    f["resid"] = [residual(fn(p), y) for fn, y, sd in gr]
    f["element_sigma"] = np.sqrt(
        np.sum(
            [
                (
                    (
                        elements(physical(p + 0.01 * d), t0)
                        - np.array(elements(physical(p - 0.01 * d), t0))
                    )
                    / 0.02
                )
                ** 2
                for d in np.linalg.cholesky(cov6).T
            ],
            axis=0,
        )
    )
    f["sigma"] = np.sqrt(cov6.diagonal())
    f["epoch_tdb_jd"] = t0
    print(
        np.round(f["el"], 4),
        np.round(f["element_sigma"][:4], 5),
        np.round([f["chi2"], *p[4:], *f["p5_res"]], 4),
        flush=True,
    )
    return f


def models():
    out = {}
    for use17 in [False, True]:
        for sd, floor in [(None, 0.08), (0.2, 0.08), (0.5, 0.08), (None, 0.16)]:
            gr = early_groups(use17, floor)
            q = solve(state_at(), gr, sd=sd)
            out[f"{2017 if use17 else 2019}_{sd}_{floor}"] = annotate(q, gr)
    return out


def nov():
    info = load(O / "windowNOV.json")
    a, w, rows = read("NOV")
    cal(a, rows)
    path = []
    for p in [state_at(), np.array(load(O / "orbits.json")["2017_None_0.08"]["p"])]:
        b, d = motion(w, rows, p)
        v = sample(a, b + d)
        gr = groups(rows)
        z = empirical(v, gr, np.array(info["norm"]))
        print("Nov", b, v, z, flush=True)
        path.append(dict(xy=b, shift=d, v=v, z=z))
    dump(O / "fixedNOV.json", clean(path))
    paths = [np.array(info["delta"]) + info[k]["xy"] for k in ("fixed", "window")]
    paths += [
        np.array(info["delta"]) + load(O / "relaxedNOV.json")["window"]["xy"],
        path[0]["xy"] + path[0]["shift"],
    ]
    data, w = collect("NOV", paths, rows)
    fig, axes = plt.subplots(2, 4, figsize=(10, 5.5), layout="constrained")
    for j, (label, ds, pp) in enumerate(
        zip(["Fixed", "Window", "Four-frame", "2017 profile"], data, paths)
    ):
        psf, imgs = measure(ds, pp, rows, w)
        for i, ax in enumerate(axes[:, j]):
            im = imgs[i][-1]
            scale = mad(im)
            ax.imshow(
                im, origin="lower", vmin=-2.5 * scale, vmax=4 * scale, cmap="gray"
            )
            ax.plot([19, 19], [26, 30], color="orange")
            ax.plot([26, 30], [19, 19], color="orange")
            if i == 0:
                ax.set_title(label)
            ax.set_xticks([])
            ax.set_yticks([])
            if j == 0:
                ax.set_ylabel(["Early", "Late"][i])
    fig.suptitle("November 1   /   HSC g difference images, 6.55 arcsec across")
    fig.savefig(O / "november.png", dpi=135)


if __name__ == "__main__":
    dump(O / "orbits.json", models())
    nov()
