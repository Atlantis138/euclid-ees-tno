"""EXPLORATORY. Repeat the population and per-object tests with fluxes measured at the position found in the pixels (output of s32).
Outputs: results/recentre.json, results/recentre.csv (per object), results/recentre_offsets.csv (per visit)."""
import argparse
import csv
import json
import pickle
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import false_discovery_control

import ees_stats as es
from ees_geom import rows
from s12_tests import individual, pool_of, population

root = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    g, W = conf["gate"], tuple(conf["pair_test"]["window_h"])
    info = {r["target"]: r for r in rows("targets.csv")}
    base = pickle.load(open(root / "results/tests.pkl", "rb"))
    obs, new, i1, i2, off = {}, {}, {}, {}, []
    for n in info:
        p = a.work / "recentre" / f"{n}.pkl"
        if not p.exists():
            continue
        R = pickle.load(open(p, "rb"))
        obs[n], new[n] = base["obs"][n], es.visits(R["real"], g)
        i1[n], i2[n] = [], []
        for x in R["inj"]:
            for q, k in ((i1, "m"), (i2, "m2")):
                v = es.visits(x[k], g)
                v["F"] = x["flux"]
                q[n].append(v)
        rep = set(R["reported"])
        for kind, L in (("real", [R["off"]]), ("injection", [x["off"] for x in R["inj"]])):
            for o in L:
                for v, z in o.items():
                    C = R["track_cov"][v]
                    off.append(dict(target=n, role=info[n]["role"], kind=kind, visit=v, position_reported=int(v in rep), east_mas=1e3 * z[0][0], north_mas=1e3 * z[0][1], err_mas=1e3 * z[3],
                                    chi=float(np.sqrt(z[0] @ np.linalg.inv(z[1] + C) @ z[0] / 2)), used=int(z[3] < 0.030)))
    rng = np.random.default_rng([conf["seed"], 33])
    fam = {"A": [n for n in info if info[n]["role"] == "PRIMARY" and n in obs], "B": [n for n in info if info[n]["role"] == "EXTENSION" and n in obs]}
    out = dict(objects={k: len(v) for k, v in fam.items()})
    for f, L in fam.items():
        for lab, o, i in (("track", obs, i1), ("recentred", new, i2)):
            r = population(L, o, i, W, rng, conf)
            out[f"D_{f}_{lab}"] = {k: r[k] for k in ("n", "T_obs", "T_null", "D", "D_ci95", "p_one_sided")}
    q = [r for r in off if r["used"]]
    for kind in ("real", "injection"):
        for rp in (1, 0):
            x = [r for r in q if r["kind"] == kind and r["position_reported"] == rp]
            d = np.hypot([r["east_mas"] for r in x], [r["north_mas"] for r in x])
            out[f"offset_{kind}_{'reported' if rp else 'unreported'}"] = dict(visits=len(x), median_mas=float(np.median(d)), p90=float(np.percentile(d, 90)), p99=float(np.percentile(d, 99)), n_gt_50=int((d > 50).sum()),
                                                                              frac_gt_50=float((d > 50).mean()), n_gt_100=int((d > 100).sum()), rms_chi=float(np.sqrt(np.mean([r["chi"]**2 for r in x]))))
    pool = pool_of(i2)
    T = []
    mx = {}
    for r in off:
        if r["kind"] == "real" and r["used"]:
            d = float(np.hypot(r["east_mas"], r["north_mas"]))
            if d > mx.get(r["target"], (0, ""))[0]:
                mx[r["target"]] = (d, r["visit"])
    for f, L in fam.items():
        P = [individual(n, new[n], pool, info[n], np.random.default_rng([conf["seed"], int(n[3:]), 33]), conf, W) for n in L]
        p = np.array([r["p"] if r["status"] == "tested" else 1.0 for r in P])
        bh = false_discovery_control(p, method="bh")
        by = false_discovery_control(p, method="by")
        o = np.array([base["R"][n]["p_bh"] for n in L])
        th = conf["individual"]["bh_q"]
        out[f"individual_{f}"] = dict(bh_track=int((o <= th).sum()), bh_recentred=int((bh <= th).sum()), by_recentred=int((by <= th).sum()), both=int(((o <= th) & (bh <= th)).sum()), lost=[n for n, x, y in zip(L, o, bh) if x <= th < y], lost_p_gt_0p05=[n for n, x, y in zip(L, o, p) if x <= th and y > 0.05])
        for n, x, y, z in zip(L, p, bh, o):
            v0, v1 = obs[n], new[n]
            c = [v for v in v0["visit"] if v in v1["visit"]]
            r = [v1["f"][v1["visit"].index(v)] / v0["f"][v0["visit"].index(v)] for v in c]
            T.append(dict(target=n, family=f, p_track=base["R"][n]["p"], p_bh_track=z, p_recentred=x, p_bh_recentred=y, max_offset_mas=mx.get(n, (np.nan, ""))[0], max_offset_visit=mx.get(n, (np.nan, ""))[1], max_flux_change=float(max(r, key=lambda u: abs(np.log(max(u, 1e-3))))) if r else np.nan))
    ratio = [t["max_flux_change"] for t in T if np.isfinite(t["max_flux_change"])]
    out["largest_visit_flux_change"] = {k: int(np.sum(np.array(ratio) > v)) for k, v in (("gt_1.05", 1.05), ("gt_1.10", 1.1), ("gt_1.20", 1.2), ("gt_1.50", 1.5))}
    json.dump(out, open(root / "results/recentre.json", "w"), indent=1, default=float)
    for name, X in (("recentre.csv", T), ("recentre_offsets.csv", off)):
        with open(root / "results" / name, "w", newline="") as fo:
            w = csv.DictWriter(fo, list(X[0]), lineterminator="\n")
            w.writeheader()
            w.writerows([{k: (f"{x:.5g}" if isinstance(x, float) else x) for k, x in r.items()} for r in X])
    F, OFFN = [], {}
    for r in off:
        if r["kind"] == "real":
            OFFN.setdefault(r["target"], {})[r["visit"]] = r
    for n in obs:
        v0, v1 = obs[n], new[n]
        used = OFFN.get(n, {})
        for j, v in enumerate(v0["visit"]):
            k = v1["visit"].index(v) if v in v1["visit"] else None
            o = used.get(v)
            F.append(dict(target=n, visit=v, flux_uJy=v0["f"][j], sigma_uJy=float(v0["C"][j, j]**0.5), flux_recentred_uJy="" if k is None else v1["f"][k], sigma_recentred_uJy="" if k is None else float(v1["C"][k, k]**0.5),
                          offset_mas="" if o is None else float(np.hypot(o["east_mas"], o["north_mas"])), offset_err_mas="" if o is None else o["err_mas"], moved=0 if o is None else o["used"]))
    with open(root / "results/recentre_flux.csv", "w", newline="") as fo:
        w = csv.DictWriter(fo, list(F[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: (f"{x:.5g}" if isinstance(x, float) else x) for k, x in r.items()} for r in F])
    pickle.dump(dict(new=new, inj=i2), open(a.work / "recentre_visits.pkl", "wb"))
    for k, v in out.items():
        print(k, json.dumps(v, default=lambda x: round(float(x), 4)))


if __name__ == "__main__":
    main()
