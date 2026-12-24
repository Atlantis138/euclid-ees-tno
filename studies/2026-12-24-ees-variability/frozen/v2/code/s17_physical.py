"""Physical scale of the excess variance and the effect of adding coverage without a reported position (protocol Sections 5 and 9).

S2 = mean[(fi - fj)^2 - Vij] / F^2 per object and lag window, F the GLS mean flux, objects with F / sigma_F > 15. The same quantity of the
matched constant injections is subtracted. sqrt(S2 / 2) is the rms relative fluctuation per visit if visits are uncorrelated.
Outputs: results/structure_function.csv, results/selection_effect.json
"""
import argparse
import csv
import json
import pickle
from pathlib import Path

import numpy as np
import yaml

import ees_stats as es
from ees_geom import rows
from s12_tests import FB, draw, load_all, mag, pdet, population

root = Path(__file__).resolve().parents[1]


def s2(v, w, mask=None):
    if len(v["f"]) < 2:
        return np.nan
    p = es.pairs(v)
    q = (p["lag"] > w[0]) & (p["lag"] <= w[1])
    if mask is not None:
        q &= mask(v, p)
    F = es.constant_fit(v)
    if not q.any() or not F[1] > 15 * F[2]:
        return np.nan
    return float((p["ex"][q]).mean() / F[1]**2)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    info, obs, inj = load_all(a.work, conf, "matched")
    T = pickle.load(open(root / "results/tests.pkl", "rb"))
    rng = np.random.default_rng([conf["seed"], 17])
    fam = {"A": [n for n in info if info[n]["role"] == "PRIMARY"], "B": [n for n in info if info[n]["role"] == "EXTENSION"]}
    out = []
    mg = {n: float(mag(T["R"][n]["mu"])) if T["R"].get(n, {}).get("status") == "tested" else np.nan for n in info}
    for f in "AB":
        for cn, lo, hi in (("all", -9, 99), ("<25", -9, 25), ("25-25.5", 25, 25.5), ("25.5-26", 25.5, 26), (">26", 26, 99)):
            for w in es.WINDOWS:
                D, I = [], []
                for n in fam[f]:
                    if n not in obs or not (lo <= mg[n] < hi):
                        continue
                    x = s2(obs[n], w)
                    y = np.array([s2(v, w) for v in inj[n]])
                    y = y[np.isfinite(y)]
                    if np.isfinite(x) and len(y) >= 3:
                        D.append(x), I.append(y.mean())
                if len(D) < 8:
                    continue
                D, I = np.array(D), np.array(I)
                d = D - I
                bs = d[rng.integers(0, len(d), (10000, len(d)))].mean(1)
                bm = np.median(d[rng.integers(0, len(d), (10000, len(d)))], 1)
                out.append(dict(family=f, mag_class=cn, lo_h=w[0], hi_h=w[1], n_objects=len(d), S2=d.mean(), S2_lo95=np.percentile(bs, 2.5), S2_hi95=np.percentile(bs, 97.5), S2_median=np.median(d), S2_median_lo95=np.percentile(bm, 2.5), S2_median_hi95=np.percentile(bm, 97.5),
                                S2_injections=I.mean(), rms_rel=np.sqrt(max(d.mean(), 0) / 2), rms_rel_lo95=np.sqrt(max(np.percentile(bs, 2.5), 0) / 2), rms_rel_hi95=np.sqrt(max(np.percentile(bs, 97.5), 0) / 2)))
    with open(root / "results/structure_function.csv", "w", newline="") as fo:
        w = csv.DictWriter(fo, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: (f"{x:.5g}" if isinstance(x, (float, np.floating)) else x) for k, x in r.items()} for r in out])
    # originally detected versus undetected visits
    W = tuple(conf["pair_test"]["window_h"])
    det = {n: set(info[n]["phase1_detected_visits"].split("|")) for n in info}
    rep = {}
    for r in rows("positions.csv"):
        rep.setdefault(r["target"], set()).add(r["visit"])
    S = {}
    for f in "AB":
        for nm, key in (("phase1_detected", det), ("reported_position", rep)):
            def both(v, p, k=key):
                n = cur[0]
                d = np.array([x in k[n] for x in v["visit"]])
                return d[p["i"]] & d[p["j"]]

            def notboth(v, p, k=key):
                n = cur[0]
                d = np.array([x in k[n] for x in v["visit"]])
                return ~(d[p["i"]] & d[p["j"]])
            for lab, mk in (("both", both), ("at_least_one_not", notboth)):
                # population() has no access to the object name: run per object through a closure
                D, I = [], []
                from s12_tests import tstat
                cur = [None]
                for n in fam[f]:
                    if n not in obs:
                        continue
                    cur[0] = n
                    t = tstat(obs[n], W, mask=mk)
                    y = np.array([tstat(v, W, mask=mk) for v in inj[n]])
                    y = y[np.isfinite(y)]
                    if np.isfinite(t) and len(y) >= 3:
                        D.append(t), I.append(y)
                if len(D) < 5:
                    S[f"{f}_{nm}_{lab}"] = dict(n=len(D))
                    continue
                E0 = np.array([y.mean() for y in I])
                d = np.array(D) - E0
                sim = sum(y[rng.integers(0, len(y), 10000)] for y in I) / len(I)
                bs = d[rng.integers(0, len(d), (10000, len(d)))].mean(1)
                S[f"{f}_{nm}_{lab}"] = dict(n=len(d), T_obs=float(np.mean(D)), T_null=float(E0.mean()), D=float(d.mean()), ci95=[float(x) for x in np.percentile(bs, [2.5, 97.5])], p=float((1 + (sim >= np.mean(D)).sum()) / 10001))
        # visit flux relative to the object mean, detected versus undetected visits, compared with constant sources under the same detection model
        for nm, key in (("phase1_detected", det), ("reported_position", rep)):
            zz = {True: [], False: []}
            zs = {True: [], False: []}
            for n in fam[f]:
                t = T["R"].get(n, {})
                if t.get("status") != "tested" or t["mu"] <= 0:
                    continue
                v = obs[n]
                s = np.diag(v["C"])**.5
                dd = np.array([x in key[n] for x in v["visit"]])
                if dd.sum() < 1:
                    continue
                E = draw(T["pool"], v["n"], int(np.digitize(mag(t["mu"]), FB)), rng, 4000) * s
                F = t["mu"] + E
                pd = pdet(F, s)
                w = np.where(dd, pd, 1 - pd).prod(1)
                # reweight and recentre so that the conditional mean flux of the detected visits matches the data
                m0 = float((w[:, None] * F).sum(0)[dd].mean() / w.sum())
                ref = v["f"][dd].mean()
                Fm = (w[:, None] * F).sum(0) / w.sum()
                for j in range(len(dd)):
                    zz[bool(dd[j])].append((v["f"][j] - ref) / t["mu"])
                    zs[bool(dd[j])].append((Fm[j] - m0) / t["mu"])
            S[f"{f}_{nm}_level"] = {("detected" if k else "undetected"): dict(n_visits=len(zz[k]), mean_rel_to_detected=float(np.mean(zz[k])) if zz[k] else None, median=float(np.median(zz[k])) if zz[k] else None, se=float(np.std(zz[k]) / max(len(zz[k]), 1)**.5) if zz[k] else None, constant_source_expectation=float(np.mean(zs[k])) if zs[k] else None) for k in (True, False)}
    json.dump(S, open(root / "results/selection_effect.json", "w"), indent=1)
    for r in out:
        if r["mag_class"] == "all" or (r["lo_h"], r["hi_h"]) == (3, 5):
            print(r["family"], r["mag_class"], r["lo_h"], r["hi_h"], r["n_objects"], f"S2 {r['S2']:.4f} [{r['S2_lo95']:.4f},{r['S2_hi95']:.4f}] med {r['S2_median']:.4f} rms {r['rms_rel']:.3f}")
    print(json.dumps(S, indent=0)[:3500])


if __name__ == "__main__":
    main()
