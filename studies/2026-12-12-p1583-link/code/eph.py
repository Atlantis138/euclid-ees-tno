from start import *

days = np.arange(49710, 61450, 4)


def load():
    return CubicSpline(days, np.load("/tmp/eph.npy"), axis=0)


if __name__ == "__main__":
    g = np.load("results/grid0.15.npz")
    state, *_ = model("583", False, None, Path("results"), return_problem=True)
    ss = []
    for i in range(0, 47, 2):
        for z in [0, 1, -1]:
            ss.append(
                np.r_[
                    tuple(
                        state(
                            g["p"][i]
                            + z * g["cov"][i, :, 4] / np.sqrt(g["cov"][i, 4, 4]),
                            g["rv"][i],
                        )
                    )
                ]
            )
    for i in [0, 12, 23, 34, 46]:
        for delta in [25, 30, 40, 48]:
            ss.append(
                np.r_[
                    tuple(
                        state(
                            g["p"][i]
                            + (delta - g["p"][i, 4])
                            * g["cov"][i, :, 4]
                            / g["cov"][i, 4, 4],
                            g["rv"][i],
                        )
                    )
                ]
            )
    q = propagate(np.array(ss), float(g["t"]), Time(days, format="mjd")).transpose(
        1, 0, 2
    )
    q[:, :, 0] = (q[:, :, 0] + 180) % 360 - 180
    np.save("/tmp/eph", q)
    with open("results/path.csv", "w") as f:
        w = csv.writer(f)
        w.writerow("mjd ra dec minra mindec maxra maxdec".split())
        for day, v in zip(days, q[:, :72]):
            w.writerow([day, *np.round(np.r_[v[36], v.min(0), v.max(0)], 6)])
