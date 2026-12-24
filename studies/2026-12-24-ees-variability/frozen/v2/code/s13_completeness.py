"""Detectability of flux variations at the flux level (protocol Section 8), and the cadence comparison.

For every object the exposure covariance of its real measurement is used. A true light curve with the object's mean flux is integrated
over each real shutter interval, standardised residuals from the matched constant injections (or Gaussian exposure noise from the
measured covariance) are added, visits are formed as in the analysis, and the Section 6 test is applied at the per-object critical value.
Two data treatments: merged visits (primary) and single exposures at their own times (cadence study).
Outputs: completeness.csv (per shape, range, period, magnitude class), cadence.csv, completeness_objects.pkl
"""
import argparse
import csv
import json
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import yaml
from scipy.stats import beta

import ees_stats as es
from ees_geom import rows
from ees_lc import relative_flux
from s12_tests import FB, draw, mag, pdet

DM = [0.0, 0.2, 0.4, 0.6, 1.0, 1.5, 1.75]
PER = [2.0, 3.0, 3.74, 4.0, 5.0, 6.0, 7.48, 8.0, 10.0, 12.0, 14.96, 16.0, 20.0, 24.0, 32.0]
KINDS = ["sin", "double", "eclipse"]
G = {}


def cp(k, n, lev=0.95):
    a = (1 - lev) / 2
    return (0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1)), 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k)))


def q_const(F, w):
    m = (F * w).sum(1) / w.sum()
    return ((F - m[:, None])**2 * w).sum(1)


def job(a):
    n, nsim, seed = a
    m, v, R, pool, g, exp_h, pcrit = G["main"][n], G["obs"][n], G["R"][n], G["pool"], G["gate"], G["exp"], G["pcrit"]
    rng = np.random.default_rng([seed, int(n[3:])])
    ok = v["ok"]
    mids = (m["mid"][ok] - m["mid"][ok].min()) * 24
    vis = np.array(m["visit"])[ok]
    A = (vis[:, None] == np.array(v["visit"])[None]).astype(float)
    S = m["cov"][np.ix_(ok, ok)].copy()
    ps = np.where(m["info"][ok] < 0.99, g["partial_scale"]**0.5, 1.0)
    S *= ps[:, None] * ps[None]
    mu = R["mu"]
    # source noise in the covariance refers to the mean flux; it is rescaled below by the instantaneous flux where relevant (small)
    S[np.diag_indices(len(ok))] += (g["cal_exp"] * mu)**2
    Si = np.linalg.inv(S)
    C = np.linalg.inv(A.T @ Si @ A)
    W = C @ A.T @ Si
    var = np.diag(v["C"])
    wv = 1 / var
    # single-exposure analysis: full exposure covariance incl. the visit calibration term
    Se = S + (A @ A.T) * (g["cal_visit"] * mu)**2
    Sei = np.linalg.inv(Se)
    Le = np.linalg.cholesky(Se)
    one = np.ones(len(ok))
    B = Sei - np.outer(Sei @ one, one @ Sei) / (one @ Sei @ one)
    fc = int(np.digitize(mag(mu), FB))
    # critical values: merged visits from the resampled null at the study-wide threshold, single exposures at the same nominal level
    z0 = draw(pool, v["n"], fc, rng, 200000)
    q0 = q_const(z0 * var**.5, wv)
    e0 = rng.standard_normal((60000, len(ok))) @ Le.T
    infl = 1.0
    qe0 = np.einsum("ij,jk,ik->i", e0, B, e0)
    from scipy.stats import chi2
    crit = {}
    for lab, p in pcrit.items():
        crit[lab] = float(np.quantile(q0, 1 - p))
        crit[lab + "_e"] = float(chi2.isf(p, len(ok) - 1)) * float(np.quantile(qe0, 0.99) / chi2.isf(0.01, len(ok) - 1))
    out = []
    combos = [("const", 0.0, 8.0)] + [(k, d, P) for k in KINDS for d in DM[1:] for P in PER] + [("drop", d, np.nan) for d in DM[1:]]
    span = mids.max()
    det = {x for x in G["info"][n]["phase1_detected_visits"].split("|")}
    for kind, dm, P in combos:
        ph = rng.random(nsim)
        if kind == "const":
            r = np.ones((nsim, len(ok)))
        elif kind == "drop":
            r = np.stack([relative_flux("drop", mids, exp_h, P, x, dm) for x in ph * span])
        else:
            r = relative_flux(kind, np.broadcast_to(mids, (nsim, len(ok))), exp_h, P, ph[:, None, None], dm)
        r /= r.mean(1, keepdims=True)                              # same mean measured flux as the real object
        fe = mu * r
        fv = fe @ W.T
        z = draw(pool, v["n"], fc, rng, nsim)
        # source photon noise changes with flux: gain-limited term per visit
        dv = np.maximum(fv / mu, 0)
        s = np.sqrt(np.maximum(var * (1 - G["srcfrac"] * (1 - dv)), 1e-12))
        F = fv + z * s
        q = q_const(F, wv)
        e = fe + rng.standard_normal((nsim, len(ok))) @ Le.T
        qe = np.einsum("ij,jk,ik->i", e, B, e)
        out.append((kind, dm, P, nsim, *[int((q > crit[l]).sum()) for l in pcrit], *[int((qe > crit[l + "_e"]).sum()) for l in pcrit]))
    return n, len(v["f"]), float(mag(mu)), out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--res", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    ap.add_argument("--nsim", type=int, default=100)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    conf = yaml.safe_load(open(Path(__file__).resolve().parents[1] / "config/config.yaml"))
    T = pickle.load(open(a.res / "tests.pkl", "rb"))
    info = {r["target"]: r for r in rows("targets.csv")}
    names = [n for n, r in T["R"].items() if r["status"] == "tested" and info[n]["role"] in ("PRIMARY", "EXTENSION") and r["mu"] > 0][:a.limit]
    pbh = 0.05 / 428                                   # first BH step: the threshold for a single detection in the family
    G.update(main={n: pickle.load(open(a.work / "targets" / f"{n}.pkl", "rb"))["main"] for n in names}, obs=T["obs"], R=T["R"], pool=T["pool"], gate=conf["gate"], info=info,
             exp=560.52 / 3600, pcrit=dict(first=pbh, p001=1e-3, p01=1e-2, p05=0.05), srcfrac=0.25)
    with Pool(a.procs) as pool:
        res = pool.map(job, [(n, a.nsim, conf["seed"]) for n in names], chunksize=2)
    pickle.dump(res, open(a.res / "completeness_objects.pkl", "wb"))
    fam = {n: ("A" if info[n]["role"] == "PRIMARY" else "B") for n in names}
    classes = [("all", -9, 99), ("<25", -9, 25), ("25-25.5", 25, 25.5), ("25.5-26", 25.5, 26), (">26", 26, 99)]
    P = ["first", "p001", "p01", "p05"]
    R = []
    for f in "AB":
        for cn, lo, hi in classes:
            L = [r for r in res if fam[r[0]] == f and lo <= r[2] < hi]
            if not L:
                continue
            for c in range(len(L[0][3])):
                K = np.array([r[3][c][3:] for r in L])
                kind, dm, per = L[0][3][c][:3]
                ns = K[:, 0].sum()
                row = dict(family=f, mag_class=cn, shape=kind, range_mag=dm, period_h=per, n_objects=len(L), n_trials=int(ns))
                for i, l in enumerate(P):
                    for off, nm in ((1, "visit"), (5, "exposure")):
                        k = K[:, off + i].sum()
                        fr = K[:, off + i] / K[:, 0]
                        se = fr.std(ddof=1) / len(L)**.5 if len(L) > 1 else np.nan           # spread between objects dominates over binomial noise
                        row[f"{nm}_{l}"] = round(float(k / ns), 5)
                        row[f"{nm}_{l}_se"] = round(float(se), 5)
                        row[f"{nm}_{l}_lo"], row[f"{nm}_{l}_hi"] = [round(x, 5) for x in cp(int(k), int(ns))]
                R.append(row)
    with open(a.res / "completeness.csv", "w", newline="") as fo:
        w = csv.DictWriter(fo, list(R[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(R)
    for r in R:
        if r["family"] == "A" and r["mag_class"] == "all" and (r["shape"] == "const" or (r["shape"] == "sin" and r["period_h"] in (3.74, 8.0, 7.48))):
            print(r["shape"], r["range_mag"], r["period_h"], r["visit_first"], r["visit_p01"], r["exposure_first"], r["exposure_p01"])


if __name__ == "__main__":
    main()
