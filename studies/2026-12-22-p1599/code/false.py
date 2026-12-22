"""Run opposite-time PSF and reference diagnostics on rotated controls and real proposals."""

from associate import *


def vet(ps):
    if not all(ps):
        return [False] * 3
    geom = (
        min(q["n"] for q in ps) >= 2
        and mm - 1 <= ps[-1]["mag"] <= mm + 1.5
        and all(0.6 <= q["ratio"] <= 1.6 for q in ps)
    )
    consistent = geom and all(mm - 1 <= q["mag"] <= mm + 1.5 for q in ps[:2])
    cleanref = consistent and all(
        not q["ref"] or q["ref"]["flux"] < q["flux"] * 0.75 for q in ps[:2]
    )
    return [geom, consistent, cleanref]


def panel(k):
    survey = load(O / ("search" + k + ".json"))
    info = survey["info"]
    d = np.array(survey["offsets"])
    paths = []
    out = []
    for ang, v in survey["trials"].items():
        theta = np.radians(int(ang))
        c, s = np.cos(theta), np.sin(theta)
        delta = d @ np.array([[c, -s], [s, c]])
        for i, r in enumerate(v["leads"]):
            paths.append(delta * r["rate"] + r["xy"])
            out.append(dict(angle=int(ang), i=i, rank=r["rank"]))
    for start in range(0, len(paths), 180):
        pp = paths[start : start + 180]
        data, w = collect(k, pp, info)
        for j, (path, u) in enumerate(zip(pp, data), start):
            ps, _ = measure(u, path, info, w)
            out[j].update(flags=vet(ps), mag=[q["mag"] if q else None for q in ps])
        del data
    print(
        k,
        len(out),
        [(v["angle"], v["i"], round(v["rank"], 1)) for v in out if v["flags"][-1]][:10],
        flush=True,
    )
    dump(O / ("null" + k + ".json"), clean(out))


if __name__ == "__main__":
    for k in cmd:
        if k.startswith("T"):
            while not (O / ("fits" + k + ".json")).is_file():
                time.sleep(5)
        panel(k)
