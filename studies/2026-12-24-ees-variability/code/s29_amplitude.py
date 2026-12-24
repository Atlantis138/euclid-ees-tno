"""EXPLORATORY. Distribution of photometric ranges in the sample by a hierarchical likelihood.

For every object the likelihood of its single-exposure fluxes is marginalised over mean flux (analytic), phase and repeat time for a grid of
peak-to-valley ranges (sinusoid in flux). The population distribution on that grid is the non-parametric maximum likelihood solution (EM);
intervals resample objects. Checked on the matched constant injections and on simulated populations with the same sampling and errors.
Output: results/amplitude_distribution.json
"""
import argparse
import json
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import yaml

import ees_stats as es
from ees_geom import rows
from ees_lc import amp

root = Path(__file__).resolve().parents[1]
DM = np.array([0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0])
CFG = {}


def basis(t, prior, rng, n=900):
    P = np.exp(np.log(7.6) + 0.6 * rng.standard_normal(n)) if prior == "fit" else np.exp(rng.uniform(np.log(2), np.log(40), n))
    x = np.pi * (560.52 / 3600) / P
    return np.sin(2 * np.pi * (t[None] / P[:, None] + rng.random(n)[:, None])) * (np.sin(x) / x)[:, None]


def like(y, S, B):
    """log marginal likelihood on the DM grid (flat prior on mean flux)."""
    Li = np.linalg.inv(np.linalg.cholesky(S))
    z = Li @ y
    o = np.empty(len(DM))
    for k, d in enumerate(DM):
        s = (1 + amp(d) * B) @ Li.T                       # whitened shapes
        ss, sy = (s * s).sum(1), s @ z
        l = 0.5 * sy**2 / ss - 0.5 * np.log(ss)
        m = l.max()
        o[k] = m + np.log(np.exp(l - m).mean())
    return o - 0.5 * z @ z


def prep(m):
    g = CFG["gate"]
    v = es.visits(m, g)
    ok = v["ok"]
    if len(v["f"]) < 3:
        return None
    mu = es.constant_fit(v)[1]
    if mu <= 0:
        return None
    S = m["cov"][np.ix_(ok, ok)].copy()
    ps = np.where(m["info"][ok] < 0.99, g["partial_scale"]**0.5, 1.0)
    S *= ps[:, None] * ps[None]
    vis = np.array(m["visit"])[ok]
    S += np.eye(len(ok)) * (g["cal_exp"] * mu)**2 + (vis[:, None] == vis[None]) * (g["cal_visit"] * mu)**2
    return (m["mid"][ok] - m["mid"][ok].min()) * 24, m["flux"][ok], S, mu


def job(a):
    n, work, sims = a
    rng = np.random.default_rng([29, int(n[3:])])
    r = prep(pickle.load(open(work / "targets" / f"{n}.pkl", "rb"))["main"])
    if r is None:
        return n, None
    t, y, S, mu = r
    B, Bu = basis(t, "fit", rng), basis(t, "uniform", rng)
    out = dict(mu=mu, real=like(y, S, B), real_u=like(y, S, Bu), const=[], sim={})
    p = work / "controls/matched" / f"{n}.pkl"
    for rec in pickle.load(open(p, "rb"))["recs"][:3]:
        for x in rec["inj"]:
            q = prep(x["m"]) if x["m"] is not None else None
            if q is not None:
                out["const"].append(like(q[1], q[2], basis(q[0], "fit", rng)))
    L = np.linalg.cholesky(S)
    for lab, draw in sims.items():                          # simulated populations: log-normal ranges
        d = np.exp(np.log(draw[0]) + draw[1] * rng.standard_normal())
        P = np.exp(np.log(7.6) + 0.6 * rng.standard_normal())
        ph = rng.random()
        s = np.sin(2 * np.pi * (t / P + ph))
        if draw[2] == "double":                              # unequal double-peaked shape analysed as a sinusoid
            s = 0.88 * np.sin(2 * np.pi * (t / P + ph)) + 0.12 * np.sin(np.pi * (t / P) + 6 * ph)
        out["sim"][lab] = (like(mu * (1 + amp(d) * s) + L @ rng.standard_normal(len(t)), S, B), d)
    return n, out


def em(L, it=400):
    L = np.exp(L - L.max(1, keepdims=True))
    w = np.full(L.shape[1], 1 / L.shape[1])
    for _ in range(it):
        p = L * w
        w = (p / p.sum(1, keepdims=True)).mean(0)
    return w


def summary(L, rng, nb=200):
    def s(w):
        c = np.cumsum(w)
        f = lambda x: float(1 - np.interp(x, DM, c - w / 2))
        return [float(np.interp(0.5, c - w / 2, DM)), *[f(x) for x in (0.15, 0.2, 0.3, 0.5, 0.75, 1.0)], float((w * DM).sum())]
    b = np.array([s(em(L[rng.integers(0, len(L), len(L))], 150)) for _ in range(nb)])
    k = ["median_range", "frac_gt_0.15", "frac_gt_0.2", "frac_gt_0.3", "frac_gt_0.5", "frac_gt_0.75", "frac_gt_1.0", "mean_range"]
    v = s(em(L))
    return {a: dict(value=round(x, 3), lo95=round(float(y), 3), hi95=round(float(z), 3)) for a, x, y, z in zip(k, v, *np.percentile(b, [2.5, 97.5], axis=0))}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    CFG.update(yaml.safe_load(open(root / "config/config.yaml")))
    info = {r["target"]: r for r in rows("targets.csv")}
    sims = {"median 0.25, width 0.7": (0.25, 0.7, "sin"), "median 0.4, width 0.5": (0.4, 0.5, "sin"), "median 0.25, width 0.7, double-peaked": (0.25, 0.7, "double")}
    names = [n for n in info if info[n]["role"] in ("PRIMARY", "EXTENSION") and (a.work / "controls/matched" / f"{n}.pkl").exists()]
    with Pool(4) as p:
        R = dict(p.map(job, [(n, a.work, sims) for n in names], chunksize=4))
    rng = np.random.default_rng(29)
    A = [n for n in names if info[n]["role"] == "PRIMARY" and R[n]]
    B = [n for n in names if info[n]["role"] == "EXTENSION" and R[n]]
    out = dict(grid=DM.tolist())
    st = lambda L, k: np.array([R[n][k] for n in L])
    out["A"] = dict(n=len(A), **summary(st(A, "real"), rng), weights=[round(float(x), 4) for x in em(st(A, "real"))])
    out["A_uniform_period_prior"] = dict(n=len(A), **summary(st(A, "real_u"), rng))
    for lab, lo, hi in (("A_VIS_lt_25", 0, 25), ("A_VIS_25_25.5", 25, 25.5), ("A_VIS_25.5_26", 25.5, 26), ("A_VIS_gt_26", 26, 99)):
        L = [n for n in A if lo <= 23.9 - 2.5 * np.log10(R[n]["mu"]) < hi]
        out[lab] = dict(n=len(L), **summary(st(L, "real"), rng))
    out["B"] = dict(n=len(B), **summary(st(B, "real"), rng))
    C = np.array([x for n in A for x in R[n]["const"]])
    out["check_constant_injections"] = dict(n=len(C), **summary(C, rng, 60))
    for lab in sims:
        L = np.array([R[n]["sim"][lab][0] for n in A])
        d = np.array([R[n]["sim"][lab][1] for n in A])
        s = summary(L, rng, 100)
        s["truth"] = dict(median_range=round(float(np.median(d)), 3), **{f"frac_gt_{x}": round(float((d > x).mean()), 3) for x in (0.15, 0.2, 0.3, 0.5, 0.75, 1.0)}, mean_range=round(float(d.mean()), 3))
        out["check_simulation: " + lab] = s
    json.dump(out, open(root / "results/amplitude_distribution.json", "w"), indent=1)
    for k, v in out.items():
        if isinstance(v, dict):
            print(k, v.get("n", ""), {q: (x["value"], x["lo95"], x["hi95"]) for q, x in v.items() if isinstance(x, dict) and "value" in x}, v.get("truth", ""))


if __name__ == "__main__":
    main()
