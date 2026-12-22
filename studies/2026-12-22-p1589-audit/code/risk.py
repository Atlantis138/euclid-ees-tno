"""Precision check of the unrelated-mover calculation and approximate HSC bank acceptance."""

import null as m
from null import *

sys.path.insert(1, str(prior / "code"))
import search
from scipy.stats import beta


def bank():
    out = {}
    for k in ["central", "east", "west", "south"]:
        gs, ts, _ = search.read(k)
        pred, _ = search.motions(k, gs, ts)
        times = np.array([t.mean() for t in ts])
        shift = (pred - pred[:, :1]) * search.scale(gs[0][0])
        _, ii = np.unique(np.round(shift[:, 2] / 0.20), axis=0, return_index=True)
        u = shift[ii, 1:].reshape(len(ii), 4)
        out[k] = (cKDTree(u), times)
    return out


if __name__ == "__main__":
    fields = load(R / "field.json")
    q = load(R / "null.json")
    limits = q["limits"]
    delta, r, rem, _ = population()
    rates = r[delta <= 2]
    shifts = rem[delta <= 2]
    # independent of original random sequence
    m.rng = np.random.default_rng(5891223)
    reps = []
    for _ in range(10):
        stat, draws = generate(fields, rates, None, 0.05, limits, par["null_draws"])
        reps.append(stat["counts"])
    n = par["null_draws"] * len(reps)
    counts = np.sum(reps, axis=0)
    ci = np.array(
        [
            beta.ppf(0.025, counts, n - counts + 1),
            beta.ppf(0.975, counts + 1, n - counts),
        ]
    ).T
    nominal = integrate(fields, rates, np.hypot(0.05, 1 / b[1]), limits)
    checks = []
    for i, e in enumerate(nominal):
        p = e["probability"]
        vals = np.array([v["rates"][i]["probability"] for v in q["tests"]])

        def risk(p):
            return -np.expm1(-p * q["tile_area"] * np.array(par["density"]))

        checks.append(
            dict(
                level=e["level"],
                range=[min(vals), max(vals)],
                central=p,
                mc=counts[i] / n,
                mc95=ci[i],
                poisson=risk(p),
                worst=risk(max(vals)),
                gaussian_kernel_ceiling=e["kernel_upper"],
            )
        )
    print(checks[0])
    out = dict(
        seed=5891223,
        N=n,
        repetitions=reps,
        density=par["density"],
        area=q["tile_area"],
        checks=checks,
    )
    save("risk", out)
    # nearest 4-D bank shift, noiseless true positions. Geometric diagnostics only.
    ids, select, sample, _, metric = draws
    bs = bank()
    stat = []
    for j, (k, (tree, times)) in enumerate(bs.items()):
        use = np.flatnonzero(ids // 72 == j)
        u = sample[use, None, :] * ((times[1:] - times[0]) * 24)[None, :, None]
        u += shifts[select[use], 2:] - shifts[select[use], 1:2]
        d = tree.query(u.reshape(-1, 4), distance_upper_bound=1.201)[0]
        stat.append(
            dict(
                tile=k,
                n=len(use),
                bank=tree.n,
                accept=[
                    dict(
                        radius=v,
                        total=int((d <= v).sum()),
                        within=[
                            int(((d <= v) & (metric[use] <= a)).sum()) for a in limits
                        ],
                    )
                    for v in [0.3, 0.6, 1.2]
                ],
            )
        )
    print(stat[0])
    out["geometry"] = stat
    save("risk", out)
