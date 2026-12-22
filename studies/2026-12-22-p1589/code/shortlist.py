from fit import *

tile = cmd[0]
a = load(O / ("scan_" + tile + ".json"))
t = Time(a["utc_mjd"], format="mjd")
out = []
for r in a["tests"][0]["leads"]:
    if r["minimum"] < 3:
        continue
    fit = solve(
        r["initial"],
        [(track(t[i : i + 1]), np.array([r["path"][i]]), 0.16) for i in range(3)],
    )
    print(r["sky"], fit["p"], fit["chi2"], fit["el"], fit["p5_res"], fit["z"][-6:])
    out.append(dict(proposal=r, approximate=fit))
dump(O / ("shortlist_" + tile + ".json"), out)
