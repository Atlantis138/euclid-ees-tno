"""Check consistency and summarize survey scope without treating overlaps as distinct area."""

from base import *
from collections import Counter


def count(k):
    sets = load(O / ("search" + k + ".json"))["trials"]
    a = load(O / ("null" + k + ".json"))
    vetted = load(O / ("fits" + k + ".json"))
    return dict(
        key=k,
        area_arcmin2=sets["0"]["stats"][2]["area"],
        n=len(sets["0"]["leads"]),
        null=len(a) - len(sets["0"]["leads"]),
        morphology=sum(v["angle"] == 0 and v["flags"][0] for v in a),
        orbits=[v["id"] for v in vetted if v["noP5"]["pass"]],
        clean=[[v["angle"], v["i"]] for v in a if v["flags"][-1]],
        n_warp=len(load(O / (k + ".json"))["rows"]),
    )


if __name__ == "__main__":
    panels = [count("T%+02d" % n) for n in range(-4, 5)]
    a = load(O / "family.json")
    g = a["grid"]
    x = np.array([r["p"] for r in g])
    summary = {
        k: sum(r[k] for r in panels)
        for k in ["area_arcmin2", "n", "null", "morphology", "n_warp"]
    }
    lines = load(O / "link_itf.json")["tests"]
    second = load(O / "retry.json")
    rows = {r["index"]: r for r in lines + second}
    ok = [
        q
        for q in rows.values()
        if q.get("chi2", 1e6) < 25 + a["nominal"]["None"]["chi2"]
        and q["maxz"] < 4
        and q["chi2"] < 3 * q["dof"]
        and q["el"][0] > 0
        and 15 <= q["p"][4] <= 150
        and abs(q["p"][5]) <= 11
    ]
    itf = dict(
        tried=len(lines),
        initial_converged=sum(bool(r.get("converged")) for r in lines),
        retried=len(second),
        converged=sum(bool(r.get("converged")) for r in rows.values()),
        loose=len(ok),
        passing_numerical=sum(q["converged"] for q in ok),
        indices=[q["index"] for q in ok if q["converged"]],
    )
    out = dict(
        tiles=panels,
        totals=summary,
        n_grid=len(g),
        range_limits=[x[:, 4].min(), x[:, 4].max()],
        itf=itf,
    )
    dump(O / "scorecard.json", out)
    print(summary, out["range_limits"], itf)
