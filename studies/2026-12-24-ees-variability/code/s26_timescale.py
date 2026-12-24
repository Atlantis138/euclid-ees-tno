"""EXPLORATORY. Characteristic photometric repeat time of the population from the rise of the exposure-level structure function.

Model: every object varies as a stationary periodic signal with relative variance s2 and repeat time P, random phase.
E[S2(lag)] = 2 <s2> [1 - E_P cos(2 pi lag / P)], with a log-normal distribution of P (weighted by variance, so strong variables dominate).
Intervals from resampling objects. A second fit allows a constant offset (unmodelled white error common to all lags).
Output: results/timescale.json
"""
import argparse
import json
import pickle
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import yaml

import ees_stats as es
from ees_geom import rows

root = Path(__file__).resolve().parents[1]
E = np.array([0.2, 0.33, 0.7, 1.0, 1.3, 2.0, 3.0, 3.5, 4.0, 4.5, 5.0, 5.8, 6.8, 7.4, 8.0, 9.0, 10.5, 12, 14, 18])
_x = (np.arange(41) - 20) / 20 * 3
_w = np.exp(-_x**2 / 2)
_w /= _w.sum()


def pairs_of(a):
    n, work, g = a
    m = pickle.load(open(work / "targets" / f"{n}.pkl", "rb"))["main"]
    v = es.visits(m, g)
    ok = v["ok"]
    if len(v["f"]) < 2:
        return None
    Q, mu, s, d = es.constant_fit(v)
    if not mu > 15 * s:
        return None
    S = m["cov"][np.ix_(ok, ok)].copy()
    ps = np.where(m["info"][ok] < 0.99, g["partial_scale"]**0.5, 1.0)
    S *= ps[:, None] * ps[None]
    vis = np.array(m["visit"])[ok]
    S += np.eye(len(ok)) * (g["cal_exp"] * mu)**2 + (vis[:, None] == vis[None]) * (g["cal_visit"] * mu)**2
    i, j = np.triu_indices(len(ok), 1)
    lag = np.abs(m["mid"][ok][i] - m["mid"][ok][j]) * 24
    V = (S[i, i] + S[j, j] - 2 * S[i, j]) / mu**2
    x = (m["flux"][ok][i] - m["flux"][ok][j])**2 / mu**2 - V
    # per lag bin: weighted sums with weights 1 / V^2 capped by an assumed intrinsic scatter of 0.05
    w = 1 / (V**2 + 0.05**2)
    k = np.digitize(lag, E) - 1
    out = np.zeros((3, len(E) - 1))
    for b in range(len(E) - 1):
        q = k == b
        out[:, b] = w[q].sum(), (w * x)[q].sum(), (w * lag)[q].sum()
    return out


def model(t, P0, sl):
    P = P0 * np.exp(sl * _x)
    return 1 - (np.cos(2 * np.pi * t[:, None] / P[None]) * _w).sum(1)


def fit(Y, T, s, offset):
    best = (1e99,)
    for sl in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0):
        for P0 in np.exp(np.arange(np.log(2), np.log(24), 0.02)):
            A = 2 * model(T, P0, sl)[:, None]
            if offset:
                A = np.column_stack([A, np.ones(len(T))])
            W = A / s[:, None]
            c, *_ = np.linalg.lstsq(W, Y / s, rcond=None)
            r = float((((A @ c) - Y)**2 / s**2).sum())
            if r < best[0]:
                best = (r, P0, sl, *c)
    return best


def boot(a):
    Z, seed, s, offset, n = a
    rng = np.random.default_rng([26, seed])
    o = []
    for _ in range(n):
        q = Z[rng.integers(0, len(Z), len(Z))].sum(0)
        o.append(fit(q[1] / q[0], q[2] / q[0], s, offset)[1:])
    return o


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--nboot", type=int, default=100)
    a = ap.parse_args()
    g = yaml.safe_load(open(root / "config/config.yaml"))["gate"]
    info = {r["target"]: r for r in rows("targets.csv")}
    with Pool(4) as p:
        Z = [z for z in p.map(pairs_of, [(n, a.work, g) for n in info if info[n]["role"] == "PRIMARY"], chunksize=8) if z is not None]
        Z = np.array(Z)
        rng = np.random.default_rng(26)
        q = Z.sum(0)
        Y, T = q[1] / q[0], q[2] / q[0]
        b = np.array([(lambda u: u[1] / u[0])(Z[rng.integers(0, len(Z), len(Z))].sum(0)) for _ in range(2000)])
        s = b.std(0)
        out = dict(n_objects=len(Z), lag_h=T.tolist(), S2=Y.tolist(), S2_sd=s.tolist())
        for lab, of in (("no_offset", False), ("free_offset", True)):
            f = fit(Y, T, s, of)
            B = np.array(sum(p.map(boot, [(Z, k, s, of, a.nboot // 4) for k in range(4)]), []))
            pc = np.percentile(B, [2.5, 16, 84, 97.5], axis=0)
            out[lab] = dict(chi2=f[0], n_bins=len(Y), P_median_h=f[1], P_ci95=[float(pc[0, 0]), float(pc[3, 0])], P_ci68=[float(pc[1, 0]), float(pc[2, 0])], sigma_lnP=f[2], sigma_ci68=[float(pc[1, 1]), float(pc[2, 1])], rms_relative=float(max(f[3], 0)**0.5), rms_ci95=[float(max(x, 0)**.5) for x in (pc[0, 2], pc[3, 2])], offset=(f[4] if of else None), offset_ci95=[float(pc[0, 3]), float(pc[3, 3])] if of else None)
    json.dump(out, open(root / "results/timescale.json", "w"), indent=1)
    print(np.round(np.array([T, Y, s]).T, 4))
    for k in ("no_offset", "free_offset"):
        print(k, json.dumps(out[k]))


if __name__ == "__main__":
    main()
