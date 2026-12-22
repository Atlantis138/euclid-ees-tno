"""Blind recovery of 90 ideal PSFs in the raw warps on a representative tile."""

from search import *


def mags():
    t = next(
        q for q in load(A / "data/phase1_tracks.json")["tracks"] if "P1-599" in str(q)
    )
    return [q["mag"] for q in t["dets"]]


def test(k):
    s = load(O / ("search" + k + ".json"))
    rng = np.random.default_rng(cfg["seed"])
    state = load(O / (k + ".json"))["state"]
    centers = []
    mm = np.median(mags())
    rmag = np.repeat(mm + np.array(cfg["injection_relative"]), 30)
    rates = rng.uniform(0.94, 1.06, len(rmag))
    seen = np.zeros(len(rmag), int)
    offset = dict(zip([v["t"] for v in s["info"]], np.array(s["offsets"])))

    def add(a, valid, tm, w, seeing):
        if not centers:
            while len(centers) < len(rmag):
                x = rng.uniform(85, np.array(a.shape[::-1]) - 85)
                if all(np.linalg.norm(x - y) > 65 for y in centers):
                    centers.append(x)
        for i, (pt, f, rate) in enumerate(
            zip(centers, 10 ** (0.4 * (27 - rmag)), rates)
        ):
            x, y = pt + offset[tm] * rate
            u, v = np.rint([x, y]).astype(int)
            sl = np.s_[v - 10 : v + 11, u - 10 : u + 11]
            yy, xx = np.mgrid[-10:11, -10:11]
            model = np.exp(-((xx + u - x) ** 2 + (yy + v - y) ** 2) / (2 * seeing**2))
            mask = valid[sl]
            if (model * mask).sum() > 0.92 * model.sum():
                seen[i] += 1
            a[sl] += f * model * mask / model.sum()

    r = search(k, add)
    before = s["trials"]["0"]["leads"]
    after = r["trials"]["0"]["leads"]

    def match(p, rows):
        return max(
            [r["rank"] for r in rows if np.linalg.norm(p - r["xy"]) * pix < 0.6],
            default=0,
        )

    z = [
        dict(
            xy=x, mag=m, rate=h, frames=v, prior=match(x, before), found=match(x, after)
        )
        for x, m, h, v in zip(centers, rmag, rates, seen)
    ]
    for m in sorted(set(rmag)):
        a = [t for t in z if t["mag"] == m]
        print(
            m,
            sum(q["found"] > 0 for q in a),
            sum(q["prior"] > 0 for q in a),
            np.median([q["frames"] for q in a]),
        )
    dump(O / ("injected" + k + ".json"), dict(vis=mags(), state=state, trials=z))


if __name__ == "__main__":
    test(cmd[0])
