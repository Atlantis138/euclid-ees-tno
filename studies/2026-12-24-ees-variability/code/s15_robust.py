"""Pre-specified robustness checks R1-R5 (protocol Section 6), computed for every tested object, plus two-state amplitudes.

R6 (image inspection) is manual and recorded in config/inspection.csv (target, verdict, note).
Outputs: results/robustness.csv, WORK-independent; reads targets/*.pkl and results/tests.pkl.
"""
import argparse
import csv
import json
import pickle
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import chi2

import ees_stats as es
from ees_geom import rows
from s12_tests import FB, draw, mag, qstat


def pval(v, pool, rng, N=100000):
    """Section 6 p-value for any alternative set of visit fluxes."""
    if len(v["f"]) < 2:
        return np.nan, np.nan, np.nan, 0
    Q, mu, s, d = es.constant_fit(v)
    var = np.diag(v["C"])
    z = draw(pool, v["n"], int(np.digitize(mag(mu), FB)), rng, N)
    q, _ = qstat(z * var**.5, var)
    return float((1 + (q >= Q).sum()) / (1 + N)), float(Q), float(mu), d


def lovo_measure(R):
    m = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in R["main"].items()}
    cov = np.zeros_like(m["cov"])
    vis = np.array(m["visit"])
    for v in dict.fromkeys(vis):
        q = np.where(vis == v)[0]
        if v in R["lovo"]:
            L = R["lovo"][v]
            assert list(L["idx"]) == list(q)
            m["status"][q], m["flux"][q], m["var"][q], m["chi"][q] = L["status"], L["flux"], L["var"], L["chi"]
            cov[np.ix_(q, q)] = L["cov"]
        else:
            cov[np.ix_(q, q)] = R["main"]["cov"][np.ix_(q, q)]
    m["cov"] = cov
    return m


def aper_visits(R, v, g):
    a = R["aper"]
    vis = np.array(R["main"]["visit"])
    ok = np.array([i for i in v["ok"] if np.isfinite(a["flux"][i]) and a["nref"][i] >= 2], int)
    vs = [x for x in v["visit"] if (vis[ok] == x).any()]
    if len(vs) < 2:
        return None
    w = 1 / (a["var"][ok] + (g["cal_exp"] * v["fbar"])**2)
    f = np.array([(a["flux"][ok] * w)[vis[ok] == x].sum() / w[vis[ok] == x].sum() for x in vs])
    C = np.diag([1 / w[vis[ok] == x].sum() + (g["cal_visit"] * v["fbar"])**2 for x in vs])
    return dict(visit=vs, f=f, C=C, n=np.array([(vis[ok] == x).sum() for x in vs]), t=np.array([v["t"][v["visit"].index(x)] for x in vs]))


def two_state(v, rng, n=40000):
    """Posterior of the ratio faint/bright of a two-state model: every visit belongs to a bright or a faint level (all splits, equal prior),
    flat positive flux priors with F_faint <= F_bright. Accounts for the choice of the extremes."""
    f, C = v["f"], v["C"]
    k = len(f)
    if k < 2 or k > 14:
        return None
    s = np.sqrt(np.diag(C))
    lo, hi = max(0.0, f.min() - 4 * s.max()), f.max() + 4 * s.max()
    b = rng.uniform(lo, hi, n)
    a = rng.uniform(lo, hi, n)
    b, a = np.maximum(a, b), np.minimum(a, b)
    lb = -0.5 * ((f[None] - b[:, None]) / s)**2
    la = -0.5 * ((f[None] - a[:, None]) / s)**2
    L = np.logaddexp(lb, la).sum(1)
    w = np.exp(L - L.max())
    r = np.maximum(a, 1e-4) / b
    o = np.argsort(r)
    c = np.cumsum(w[o]) / w.sum()
    q = [float(r[o][min(np.searchsorted(c, p), n - 1)]) for p in (0.025, 0.16, 0.5, 0.84, 0.975)]
    return dict(ratio=q, dm=[float(-2.5 * np.log10(x)) for x in q[::-1]], neff=float(w.sum()**2 / (w**2).sum()))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--res", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    a = ap.parse_args()
    root = Path(__file__).resolve().parents[1]
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    g = conf["gate"]
    T = pickle.load(open(a.res / "tests.pkl", "rb"))
    info = {r["target"]: r for r in rows("targets.csv")}
    ins = {}
    if (root / "config/inspection.csv").exists():
        ins = {r["target"]: r for r in csv.DictReader(open(root / "config/inspection.csv"))}
    out = []
    for n in info:
        p = a.work / "targets" / f"{n}.pkl"
        if not p.exists() or n not in T["R"] or T["R"][n]["status"] != "tested":
            continue
        R, v, t = pickle.load(open(p, "rb")), T["obs"][n], T["R"][n]
        rng = np.random.default_rng([conf["seed"], int(n[3:]), 15])
        P = es.pairs(v)
        k = int(np.argmax(P["z2"]))
        i, j = int(P["i"][k]), int(P["j"][k])
        d = dict(target=n, p=t["p"], p_bh=t.get("p_bh", ""), contrast=f"{v['visit'][i]}-{v['visit'][j]}", D=v["f"][i] - v["f"][j], z=float(np.sqrt(P["z2"][k]) * np.sign(v["f"][i] - v["f"][j])), lag_h=float(P["lag"][k]))
        v1 = es.visits(lovo_measure(R), g)
        d["R1_p_lovo"] = pval(v1, T["pool"], rng)[0]
        va = aper_visits(R, v, g)
        d["R2_p_aper"], d["R2_same_sign"], d["R2_D"] = np.nan, "", np.nan
        if va is not None and len(va["f"]) >= 3:
            Q, _, _, dof = es.constant_fit(va)
            d["R2_p_aper"] = float(chi2.sf(Q, dof))
            if v["visit"][i] in va["visit"] and v["visit"][j] in va["visit"]:
                x = va["f"][va["visit"].index(v["visit"][i])] - va["f"][va["visit"].index(v["visit"][j])]
                d["R2_D"], d["R2_same_sign"] = float(x), bool(x * d["D"] > 0)
        # R3: drop the exposure with the largest standardised residual from the constant fit
        m = {q: (x.copy() if isinstance(x, np.ndarray) else x) for q, x in R["main"].items()}
        ok = v["ok"]
        z = np.abs(m["flux"][ok] - t["mu"]) / np.sqrt(m["var"][ok] + (g["cal_exp"] * t["mu"])**2)
        w = int(ok[np.argmax(z)])
        d["R3_dropped"], d["R3_z"] = m["keys"][w], float(z.max())
        m["status"][w] = "dropped"
        v3 = es.visits(m, g)
        d["R3_p_drop1"] = pval(v3, T["pool"], rng)[0]
        # R4: static flux difference under the target between the two visits of the main contrast
        vis = np.array(R["main"]["visit"])[ok]
        st = [float(np.mean(R["main"]["stat"][ok][vis == v["visit"][q]])) for q in (i, j)]
        d["R4_static_diff"], d["R4_ratio"] = st[0] - st[1], abs(d["D"]) / max(abs(st[0] - st[1]), 1e-9)
        d["R4_static_max"] = max(st, key=abs)
        d["R5_p_cv"] = pval(es.visits(R["cv"], g), T["pool"], rng)[0]
        ns = es.visits(R["noscene"], {**g, "ntemp_min": 0})
        d["p_chi2_noscene"] = float(chi2.sf(es.constant_fit(ns)[0], es.constant_fit(ns)[3])) if len(ns["f"]) >= 3 else np.nan
        d["lovo_ratio"] = pval(v1, T["pool"], rng, 10)[2] / t["mu"] if t["mu"] > 0 else np.nan
        ts = two_state(v, rng)
        if ts:
            d.update({f"dm_{q}": x for q, x in zip(("lo95", "lo68", "med", "hi68", "hi95"), ts["dm"])})
        ch = dict(R1=d["R1_p_lovo"] < 0.01, R2=(d["R2_p_aper"] < 0.05 and d["R2_same_sign"] is True) if np.isfinite(d["R2_p_aper"]) else None, R3=d["R3_p_drop1"] < 0.01, R4=d["R4_ratio"] > 4, R5=d["R5_p_cv"] < 0.01,
                  R6={"ok": True, "artefact": False}.get(ins.get(n, {}).get("verdict")))
        ch = {q: None if x is None else bool(x) for q, x in ch.items()}
        for q, x in ch.items():
            d[f"{q}_pass"] = "" if x is None else int(bool(x))
        bh = d["p_bh"] != "" and d["p_bh"] <= conf["individual"]["bh_q"]
        d["class"] = "not detected" if not bh else "contaminated" if (ch["R4"] is False or ch["R6"] is False) else "robust variation" if all(x is True for x in ch.values()) else "needs review"
        out.append(d)
    keys = list(dict.fromkeys(k for d in out for k in d))
    with open(a.res / "robustness.csv", "w", newline="") as f:
        w = csv.DictWriter(f, keys, lineterminator="\n")
        w.writeheader()
        w.writerows([{k: (f"{x:.6g}" if isinstance(x, float) else x) for k, x in d.items()} for d in out])
    from collections import Counter
    print(Counter(d["class"] for d in out))


if __name__ == "__main__":
    main()
