"""Read the withheld columns only after the numerical peak freeze."""

from joint import *
from offsetfit import full_elements


def main():
    d, x, y, ok, rows, group, w, z = allrows()
    inp = load(R / "joint.json")
    inp["recent"] = load(R / "plane_result.json")["peaks"][0]
    aug = list(csv.DictReader((old / "results/residuals2017.csv").open()))[0]
    t = Time([aug["time_utc"]])
    observed = np.array([[float(aug["ra_deg"]), float(aug["dec_deg"])]])
    scores = np.load(W / "rank_joint.npy")
    out = {}
    for k, q in inp.items():
        p1 = q["p"]
        i = q["id"]
        off = residual(track(t)(p1), observed)[0]
        item = dict(
            hsc_CminusO=off,
            hsc_miss=np.linalg.norm(off),
            elements=full_elements(p1),
            combined_rank=1 + np.sum(scores > scores[i]),
        )
        for name, s in [
            ("held2017", group == 4),
            ("early", group == 3),
            ("recent", group < 3),
        ]:
            use = np.isfinite(z[s, i])
            item[name] = dict(
                n=use.sum(),
                score=rank(z[s, i : i + 1], w[s])[0],
                values=z[s, i],
                positive=(z[s, i] > 0).sum(),
            )
        out[k] = item
        print(
            k,
            off,
            item["hsc_miss"],
            [
                (g, item[g]["n"], item[g]["score"])
                for g in ["held2017", "early", "recent"]
            ],
            flush=True,
        )
    save("heldout", clean(out))


if __name__ == "__main__":
    main()
