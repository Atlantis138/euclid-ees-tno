from maps import *

rng = np.random.default_rng(583)
jobs = json.load(open("results/jobs.json"))


def getmap(r):
    return np.load(work / (r["md5sum"] + ".npz"))


if __name__ == "__main__":
    M = []
    for t, r in sorted(jobs.items()):
        if r["OBJECT"] != "P5_color":
            continue
        d = getmap(r)
        z = d["z"]
        M.append(z)
        print(
            t,
            r["ifilter"][0],
            round(
                float(map_coordinates(z, [[70 / 0.263], [70 / 0.263]], order=1)[0]), 2
            ),
        )
    for a in [
        M,
        M[:4],
        M[4:],
        [m for i, m in enumerate(M) if i in [0, 1, 6, 7]],
        M[2:6],
        M[::2],
        M[1::2],
    ]:
        z = np.mean(a, 0)
        c = 70 / 0.263
        sn = z / mad(z)
        x, y = np.meshgrid(np.arange(-0.6, 0.61, 0.05), np.arange(-0.6, 0.61, 0.05))
        s = map_coordinates(sn, [c + y / 0.263, c + x / 0.263], order=1)
        i = np.unravel_index(s.argmax(), s.shape)
        print(
            len(a),
            round(s[12, 12], 2),
            round(s[i], 2),
            round(x[i], 2),
            round(y[i], 2),
            round(np.nanmean(sn > 5), 4),
        )
