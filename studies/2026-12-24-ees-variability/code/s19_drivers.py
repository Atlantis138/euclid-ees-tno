"""Is the population signal carried by one day, field, detector, or kind of visit? Descriptive splits of the primary statistic, batch A.

Output: results/drivers.csv (group, level, n, D, interval), results/drivers.json (leave-one-out ranges)
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pickle
import yaml

import ees_stats as es
from ees_geom import rows
from s12_tests import load_all, tstat

root = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    info, obs, inj = load_all(a.work, conf, "matched")
    W = tuple(conf["pair_test"]["window_h"])
    rng = np.random.default_rng([conf["seed"], 19])
    T = pickle.load(open(root / "results/tests.pkl", "rb"))["R"]
    ra = {r["target"]: float(r["ra_deg"]) for r in rows("positions.csv")}
    dec = {r["target"]: float(r["dec_deg"]) for r in rows("positions.csv")}
    med = np.median(list(dec.values()))
    d, lab = {}, {}
    near = {}
    for n in info:
        if info[n]["role"] != "PRIMARY" or n not in obs:
            continue
        t = tstat(obs[n], W)
        y = np.array([tstat(v, W) for v in inj[n]])
        y = y[np.isfinite(y)]
        if np.isfinite(t) and len(y) >= 3:
            d[n] = t - y.mean()
            m = pickle.load(open(a.work / "targets" / f"{n}.pkl", "rb"))["main"]
            ok = obs[n]["ok"]
            lab[n] = dict(start_day=info[n]["start_utc"][:10], ra_block=f"{int(ra[n]//2)*2}-{int(ra[n]//2)*2+2} deg", mean_static="static > 0.02 uJy" if np.abs(m["stat"][ok]).max() > 0.02 else "static <= 0.02 uJy", masked="some core pixels masked" if (m["info"][ok] < 0.99).any() else "no core pixel masked",
                          edge="an exposure within 30 px of an edge" if min(np.min(np.minimum(m["x"][ok], 2047 - m["x"][ok])), np.min(np.minimum(m["y"][ok], 2065 - m["y"][ok]))) < 30 else "all exposures > 30 px from edges", visits="3-4 visits" if len(obs[n]["f"]) <= 4 else "5-6 visits" if len(obs[n]["f"]) <= 6 else ">=7 visits",
                          tier=f"tier {info[n]['tier']}", rate="rate < 0.2 arcsec/h" if float(info[n]["phase1_rate_as_h"]) < 0.2 else "rate >= 0.2 arcsec/h")
    N = list(d)
    x = np.array([d[n] for n in N])
    R = [dict(group="all", level="all", n=len(x), D=x.mean(), lo95=np.percentile(x[rng.integers(0, len(x), (10000, len(x)))].mean(1), 2.5), hi95=np.percentile(x[rng.integers(0, len(x), (10000, len(x)))].mean(1), 97.5))]
    S = {}
    for g in next(iter(lab.values())):
        L = np.array([lab[n][g] for n in N])
        lo = []
        for u in sorted(set(L)):
            q = L == u
            if (~q).sum() > 10:
                lo.append(float(x[~q].mean()))
            if q.sum() >= 8:
                b = x[q][rng.integers(0, q.sum(), (10000, q.sum()))].mean(1)
                R.append(dict(group=g, level=u, n=int(q.sum()), D=x[q].mean(), lo95=np.percentile(b, 2.5), hi95=np.percentile(b, 97.5)))
        S[g] = dict(leave_one_level_out_min=min(lo), leave_one_level_out_max=max(lo), levels=len(set(L))) if lo else {}
    o = np.sort(x)[::-1]
    S["concentration"] = {f"top_{k}_objects_share": float(o[:k].sum() / x.sum()) for k in (1, 5, 10, 20, 50)}
    S["median_excess"] = float(np.median(x))
    S["frac_positive"] = float((x > 0).mean())
    json.dump(S, open(root / "results/drivers.json", "w"), indent=1)
    with open(root / "results/drivers.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(R[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: (f"{v:.4g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()} for r in R])
    for r in R:
        print(f"{r['group']:12s} {r['level']:40s} {r['n']:4d} {r['D']:.3f} [{r['lo95']:.3f},{r['hi95']:.3f}]")
    print(json.dumps(S))


if __name__ == "__main__":
    main()
