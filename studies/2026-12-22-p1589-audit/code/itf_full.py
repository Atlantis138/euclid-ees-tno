"""Check all earlier near-tube ground ITF rows, including very short sets."""

from common import *
from fit import *

sys.path.insert(1, str(prior / "code"))
from itf import parse, check
from collections import defaultdict


def night(n):
    return track(Time([n["mjd"]], format="mjd")), np.array([n["psf"]["radec"]]), 0.08


if __name__ == "__main__":
    np.testing.assert_allclose(check, read("itf")["control"])
    training = list(map(night, read("training")))
    last = night(read("hold")[0])
    gr = training + [last]
    ref = read("fit_link")
    ctrl = solve(ref["p"], training)
    err = np.linalg.norm(residual(last[0](ctrl["p"]), last[1]))
    full = solve(ctrl["p"], gr)
    print("control", err, full["chi2"], flush=True)
    assert abs(err - 0.057) < 0.004 and abs(full["chi2"] - ref["chi2"]) < 1.0e-4
    data = read("recheck")["records"]
    groups = defaultdict(list)
    for i, r in enumerate(data):
        l = r["line"]
        np.testing.assert_allclose(parse(l), [r["mjd"], *r["sky"]])
        groups[int(r["mjd"]), l[:12].strip() or "row" + str(i), l[77:80]].append(i)
    profile = read("profile")
    states = CubicSpline([r["s"] for r in profile], [r["p"] for r in profile])
    out = dict(held=err, chi=full["chi2"], rows=len(data), groups=[])
    for (day, key, code), idx in sorted(groups.items()):
        rows = [data[i] for i in idx]
        ts = Time([r["mjd"] for r in rows], format="mjd")
        q = np.array([r["sky"] for r in rows])
        s = np.median([r["s"] for r in rows])
        item = dict(
            name=key,
            day=day,
            site=code,
            rows=idx,
            initial_s=s,
            minutes=np.ptp(ts.mjd) * 1440,
            tries=[],
        )
        for p in [states(s), ref["p"]]:
            try:
                fn = track(ts, site(code))
                val = solve(p, gr + [(fn, q, 0.30)])
                res = residual(fn(val["p"]), q)
                mx = np.linalg.norm(res, axis=1).max()
                cost = val["chi2"] - full["chi2"]
                ok = bool(
                    val["converged"]
                    and val["el"][0] > 0
                    and cost < 25
                    and val["maxz"] < 4
                    and mx < 1
                )
                item["tries"].append(
                    dict(
                        converged=val["converged"],
                        bound=val["el"][0] > 0,
                        maxz=val["maxz"],
                        added=cost,
                        max_r=mx,
                        itf_residuals=res,
                        p=val["p"],
                        passing=ok,
                    )
                )
                if val["converged"]:
                    break
            except Exception as e:
                item["tries"].append(dict(error=str(e)[:120]))
        out["groups"].append(item)
        print(len(out["groups"]), key, str(item["tries"][-1])[:130], flush=True)
        save("itf_full", out)
