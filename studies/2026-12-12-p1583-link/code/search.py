from shift import *
from scipy.stats import qmc

z = g["cov"][23]
b = z[:, 4] / np.sqrt(z[4, 4])
L = np.linalg.cholesky((z - np.outer(b, b))[2:4, 2:4])


def run():
    basis = []
    params = []
    for i in [0, 23, 46]:
        for d in [-4, 0, 4]:
            params.append((i, d))
            basis.append(np.concatenate(state(g["p"][i] + b * d, g["rv"][i])))
    a = track(basis)
    M = np.linalg.inv(
        np.array(
            [
                [
                    ((i - 23) / 23) ** m * (d / 4) ** n
                    for m in range(3)
                    for n in range(3)
                ]
                for i, d in params
            ]
        )
    )
    coef = (M @ a.reshape(9, -1)).reshape(9, -1, 2)
    k = 23
    deriv = []
    for v in L.T:
        p = g["p"][k].copy()
        p[2:4] += v
        deriv.append(track([np.concatenate(state(p, 0))])[0] - a[4])
    maps = [sample(r) for r in records]
    print("maps", len(maps), flush=True)

    def score(par, off=0, custom=None):
        u, v, x, y = par.T
        mat = np.array([u**m * v**n for m in range(3) for n in range(3)]).T
        scores = []
        for j, (r, im) in enumerate(zip(records, maps)):
            xy = (
                mat @ coef[:, j] + x[:, None] * deriv[0][j] + y[:, None] * deriv[1][j]
                if custom is None
                else custom[:, j]
            )
            xy += off
            scores.append(
                map_coordinates(
                    im,
                    [(xy[:, 1] + 230) / 0.263, (xy[:, 0] + 230) / 0.263],
                    order=1,
                    cval=np.nan,
                )
            )
        return np.array(scores)

    weights = np.array(
        [dict(r=1, i=0.85, z=0.45, g=0.58)[r["ifilter"][0]] for r in records]
    )[:, None]
    nights = np.array([r["caldat"] for r in records])

    def stats(s):
        wt = weights * np.isfinite(s)
        return np.nansum(s * wt, 0) / np.sqrt((wt**2).sum(0))

    def describe(s):
        return dict(
            score=float(stats(s)[0]),
            n=int(np.isfinite(s).sum()),
            nights={
                n: round(
                    float(stats(np.where((nights == n)[:, None], s, np.nan))[0]), 2
                )
                for n in np.unique(nights)
            },
        )

    P = qmc.Sobol(4, seed=583).random_base2(19) * 2 - 1
    P[:, 2:] *= 3
    S = []
    for pp in np.array_split(P, 16):
        s = score(pp)
        S.extend(stats(s))
    S = np.array(S)
    print("peak", np.nanmax(S), np.nanpercentile(S, [50, 95, 99.9]), flush=True)
    out = []
    for i in np.argsort(-S):
        if (
            out
            and min(np.linalg.norm((P[i] - q["p"]) * [53, 64, 2, 2]) for q in out) < 2
        ):
            continue
        s = score(P[i : i + 1])
        out.append(dict(p=P[i].tolist(), **describe(s)))
        if len(out) == 20:
            break
    pred = track([json.load(open("results/joint.json"))[0]["state"]])
    test = describe(score(P[:1], custom=pred))
    print(out[0], test, flush=True)
    null = []
    for shift in [[15, -42], [-21, 53], [12, -30], [-11, 26]]:
        null.append(
            float(
                max(np.nanmax(stats(score(pp, shift))) for pp in np.array_split(P, 16))
            )
        )
    print(null)
    import re

    result = dict(top=out, h451856=test, wrong=null)
    Path("results/scan.json").write_text(
        json.dumps(result, indent=1).replace("NaN", "null")
    )


if __name__ == "__main__":
    run()
