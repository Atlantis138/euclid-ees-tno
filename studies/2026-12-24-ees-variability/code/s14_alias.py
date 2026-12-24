"""Period information content of the real cadence: recovery and alias rates of a one-harmonic GLS periodogram.

A period search is NOT run on real light curves here; only injected curves on the real sampling and noise are analysed.
Compared: single exposures at their own mid-times versus merged visits. The search threshold is the 99 % quantile of the
maximum power of constant sources over the whole frequency grid (global false alarm 1 %).
Output: results/alias.csv
"""
import argparse
import csv
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import yaml

from ees_geom import rows
from ees_lc import relative_flux

G = {}
PT = [2.0, 2.5, 3.0, 3.5, 3.74, 4.0, 4.5, 5.0, 6.0, 7.0, 7.48, 8.0, 10.0, 12.0, 14.96, 16.0, 20.0, 24.0]


class GLS:
    def __init__(self, t, C, fr):
        L = np.linalg.cholesky(C)
        self.Li = np.linalg.inv(L)
        w = 2 * np.pi * fr[:, None] * t[None]
        X = np.stack([np.ones_like(w), np.cos(w), np.sin(w)], -1)            # (nf, nt, 3)
        X = np.einsum("ij,fjk->fik", self.Li, X)
        self.Q = np.linalg.qr(X)[0]                                           # orthonormal basis per frequency
        o = self.Li @ np.ones(len(t))
        self.o = o / np.linalg.norm(o)

    def power(self, Y):
        """Chi2 improvement over a constant for each simulated curve (rows of Y) and frequency."""
        Z = Y @ self.Li.T
        c = (Z @ self.o)**2
        out = np.zeros((len(Z), len(self.Q)))
        for k in range(3):
            out += (Z @ self.Q[:, :, k].T)**2
        return out - c[:, None]


def job(a):
    n, nsim, seed = a
    m, v, mu, g = G["main"][n], G["obs"][n], G["R"][n]["mu"], G["gate"]
    rng = np.random.default_rng([seed, 14, int(n[3:])])
    ok = v["ok"]
    t = (m["mid"][ok] - m["mid"][ok].min()) * 24
    vis = np.array(m["visit"])[ok]
    A = (vis[:, None] == np.array(v["visit"])[None]).astype(float)
    S = m["cov"][np.ix_(ok, ok)].copy()
    ps = np.where(m["info"][ok] < 0.99, g["partial_scale"]**0.5, 1.0)
    S *= ps[:, None] * ps[None]
    S[np.diag_indices(len(ok))] += (g["cal_exp"] * mu)**2
    Si = np.linalg.inv(S)
    C = np.linalg.inv(A.T @ Si @ A)
    W = C @ A.T @ Si
    Se = S + (A @ A.T) * (g["cal_visit"] * mu)**2
    Cv = W @ Se @ W.T
    tv = W @ t
    span = t.max()
    fr = np.arange(1 / 40, 1 / 1.8, 1 / (6 * span))
    ge, gv = GLS(t, Se, fr), GLS(tv, Cv, fr)
    Le = np.linalg.cholesky(Se)
    e0 = rng.standard_normal((3000, len(t))) @ Le.T
    te, tvq = np.quantile(ge.power(e0).max(1), 0.99), np.quantile(gv.power(e0 @ W.T).max(1), 0.99)
    # spectral-window aliases of the visit spacing
    dt = float(np.median(np.diff(np.sort(tv))))
    out = []
    for dm in (0.4, 0.6, 1.0):
        for P in PT:
            r = relative_flux("sin", np.broadcast_to(t, (nsim, len(t))), 560.52 / 3600, P, rng.random(nsim)[:, None, None], dm)
            Y = mu * r + rng.standard_normal((nsim, len(t))) @ Le.T
            z = []
            for q, T, YY in ((ge, te, Y), (gv, tvq, Y @ W.T)):
                p = q.power(YY)
                k = p.argmax(1)
                det = p.max(1) > T
                good = np.abs(fr[k] - 1 / P) < 0.6 / span                      # within about half a resolution element
                z += [int(det.sum()), int((det & good).sum())]
                # how many well-separated frequencies lie within delta chi2 < 9 of the maximum (ambiguity)
                amb = [(np.diff(np.concatenate([[0], (p[i] > p[i].max() - 9).astype(int)])) == 1).sum() for i in np.where(det)[0]]
                z += [int(sum(x == 1 for x in amb))]
            out.append((dm, P, nsim, *z))
    return n, len(tv), len(t), span, dt, out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--res", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    ap.add_argument("--nsim", type=int, default=60)
    ap.add_argument("--nobj", type=int, default=80)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    conf = yaml.safe_load(open(Path(__file__).resolve().parents[1] / "config/config.yaml"))
    T = pickle.load(open(a.res / "tests.pkl", "rb"))
    info = {r["target"]: r for r in rows("targets.csv")}
    c = [n for n, r in T["R"].items() if r["status"] == "tested" and info[n]["role"] == "PRIMARY" and r["mu"] > 0 and r["n_visits"] >= 4]
    rng = np.random.default_rng([conf["seed"], 14])
    names = sorted(rng.permutation(c)[:a.nobj])
    G.update(main={n: pickle.load(open(a.work / "targets" / f"{n}.pkl", "rb"))["main"] for n in names}, obs=T["obs"], R=T["R"], gate=conf["gate"])
    with Pool(a.procs) as pool:
        res = pool.map(job, [(n, a.nsim, conf["seed"]) for n in names], chunksize=1)
    rowsout = []
    for lab, lo, hi in (("4-5 visits", 4, 5), ("6-7 visits", 6, 7), (">=8 visits", 8, 99)):
        L = [r for r in res if lo <= r[1] <= hi]
        if not L:
            continue
        for k in range(len(L[0][5])):
            K = np.array([r[5][k] for r in L], float)
            N = K[:, 2].sum()
            rowsout.append(dict(visits=lab, n_objects=len(L), median_span_h=round(float(np.median([r[3] for r in L])), 2), range_mag=K[0, 0], period_h=K[0, 1], trials=int(N),
                                exposure_detected=round(K[:, 3].sum() / N, 4), exposure_correct=round(K[:, 4].sum() / N, 4), exposure_unique=round(K[:, 5].sum() / N, 4),
                                visit_detected=round(K[:, 6].sum() / N, 4), visit_correct=round(K[:, 7].sum() / N, 4), visit_unique=round(K[:, 8].sum() / N, 4)))
    with open(a.res / "alias.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(rowsout[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rowsout)
    print(len(res), "objects")


if __name__ == "__main__":
    main()
