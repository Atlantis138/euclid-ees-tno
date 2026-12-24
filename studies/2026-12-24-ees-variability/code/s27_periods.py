"""Allowed photometric repeat times of robust variables with at least six visits (protocol Section 11). Not rotation periods.

One-harmonic GLS on single exposures at their own times, 1.8-40 h. Reported: best repeat time, all intervals within delta chi2 < 9 of the best,
global false-alarm fraction of the maximum power (constant source with the real covariance, whole grid), and leave-one-visit-out prediction:
chi2 of each visit under the model fitted without it, compared with the constant fitted without it.
Class: "single interval" only if one interval remains, the hold-out prediction beats the constant, and the interval is narrower than 25 %.
Output: results/periods.csv
"""
import argparse
import csv
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import yaml

import ees_stats as es
from s14_alias import GLS

root = Path(__file__).resolve().parents[1]


def fit_predict(t, y, S, tr, te, fr):
    """Fit constant and best sinusoid on tr, return chi2 of te for both."""
    Si = np.linalg.inv(S[np.ix_(tr, tr)])
    o = np.ones(len(tr))
    c = (y[tr] @ Si @ o) / (o @ Si @ o)
    Ste = np.linalg.inv(S[np.ix_(te, te)])
    r = y[te] - c
    k0 = float(r @ Ste @ r)
    G = GLS(t[tr], S[np.ix_(tr, tr)], fr)
    f = fr[G.power(y[tr][None])[0].argmax()]
    X = lambda q: np.column_stack([np.ones(len(q)), np.cos(2 * np.pi * f * t[q]), np.sin(2 * np.pi * f * t[q])])
    b = np.linalg.solve(X(tr).T @ Si @ X(tr) + np.diag([0, 1, 1]) * 1e-6, X(tr).T @ Si @ y[tr])
    r = y[te] - X(te) @ b
    return k0, float(r @ Ste @ r)


def job(a):
    n, work, g, seed = a
    m = pickle.load(open(work / "targets" / f"{n}.pkl", "rb"))["main"]
    v = es.visits(m, g)
    ok = v["ok"]
    Q, mu, s, d = es.constant_fit(v)
    S = m["cov"][np.ix_(ok, ok)].copy()
    ps = np.where(m["info"][ok] < 0.99, g["partial_scale"]**0.5, 1.0)
    S *= ps[:, None] * ps[None]
    vis = np.array(m["visit"])[ok]
    S += np.eye(len(ok)) * (g["cal_exp"] * mu)**2 + (vis[:, None] == vis[None]) * (g["cal_visit"] * mu)**2
    t = (m["mid"][ok] - m["mid"][ok].min()) * 24
    y = m["flux"][ok]
    fr = np.arange(1 / 40, 1 / 1.8, 1 / (10 * t.max()))
    G = GLS(t, S, fr)
    p = G.power(y[None])[0]
    k = int(p.argmax())
    rng = np.random.default_rng([seed, 27, int(n[3:])])
    e = rng.standard_normal((5000, len(t))) @ np.linalg.cholesky(S).T
    mx = np.concatenate([G.power(q).max(1) for q in np.array_split(e, 10)])
    fap = (1 + (mx >= p[k]).sum()) / (1 + len(mx))
    q = p > p[k] - 9
    b = np.flatnonzero(np.diff(np.concatenate([[0], q.astype(int), [0]])))
    seg = [(1 / fr[j - 1], 1 / fr[i]) for i, j in zip(b[::2], b[1::2])]
    X = np.column_stack([np.ones(len(t)), np.cos(2 * np.pi * fr[k] * t), np.sin(2 * np.pi * fr[k] * t)])
    Si = np.linalg.inv(S)
    c = np.linalg.solve(X.T @ Si @ X, X.T @ Si @ y)
    am = np.hypot(c[1], c[2]) / c[0]
    r = y - X @ c
    h = np.array([fit_predict(t, y, S, np.flatnonzero(vis != u), np.flatnonzero(vis == u), fr) for u in dict.fromkeys(vis)]).sum(0)
    wid = (seg[0][1] - seg[0][0]) / (1 / fr[k]) if len(seg) == 1 else np.nan
    cl = "single interval" if len(seg) == 1 and h[1] < h[0] - 9 and wid < 0.25 and fap < 0.001 and seg[0][1] < 39 else "several or wide"
    return dict(target=n, n_visits=len(v["f"]), n_exposures=len(t), span_h=round(float(t.max()), 2), vis_mag=round(23.9 - 2.5 * np.log10(mu), 2), best_repeat_time_h=round(float(1 / fr[k]), 2), delta_chi2=round(float(p[k]), 1), global_false_alarm=f"{fap:.2g}", chi2_model=round(float(r @ Si @ r), 1), dof_model=len(t) - 4,
                range_mag=round(float(2.5 * np.log10((1 + am) / (1 - am))), 2) if am < 1 else "", n_intervals=len(seg), intervals_h="; ".join(f"{x:.2f}-{z:.2f}" for x, z in seg[:12]), holdout_chi2_constant=round(float(h[0]), 1), holdout_chi2_sinusoid=round(float(h[1]), 1), period_class=cl)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    rb = [r for r in csv.DictReader(open(root / "results/robustness.csv")) if r["class"] == "robust variation"]
    T = pickle.load(open(root / "results/tests.pkl", "rb"))["R"]
    L = [r["target"] for r in rb if T[r["target"]]["n_visits"] >= 6]
    with Pool(4) as p:
        R = p.map(job, [(n, a.work, conf["gate"], conf["seed"]) for n in L], chunksize=2)
    c = {r["target"]: r["class"] for r in rb}
    for r in R:
        r["variation_class"] = c[r["target"]]
    with open(root / "results/periods.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(R[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(R)
    s = [r for r in R if r["period_class"] == "single interval"]
    print(len(R), "objects,", len(s), "with a single interval")
    for r in s:
        print(r["target"], r["n_visits"], r["span_h"], r["vis_mag"], r["best_repeat_time_h"], r["intervals_h"], r["range_mag"], r["global_false_alarm"], r["chi2_model"], r["dof_model"], r["holdout_chi2_constant"], r["holdout_chi2_sinusoid"])


if __name__ == "__main__":
    main()
