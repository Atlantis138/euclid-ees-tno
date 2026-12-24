"""Exploratory additions to the P1-417 case, written after the primary result was seen. They do not change the frozen verdict.

(1) injection-calibrated interval of the late/reference ratio (includes the loss from the extrapolated position),
(2) ratio against the joint mean of the three early visits, (3) which simple light-curve families fit, (4) brightest signal anywhere near the prediction.
Output: results/p1417/supplement.json
"""
import argparse
import json
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import yaml
from scipy.stats import norm

import ees_stats as es
from ees_lc import relative_flux
from s11_case import contrast, init, limits, one_track, ratio_profile

root = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    g = conf["gate"]
    D = pickle.load(open(a.work / "case_P1-417.pkl", "rb"))
    R, v, m = D["R"], D["visits"], D["main"]
    ref, late = R["ref"], R["late"]
    F = R["injections"]["const_early"]["flux"]
    f, C, _ = contrast(v, ref, late)
    lateset = {"66306", "66308"}
    P = a.work / "case_P1-417_grid.pkl"
    grid = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
    if not P.exists():
        with Pool(a.procs, initializer=init, initargs=(a.work, root / "results/coverage_geom.csv", "P1-417", conf["engine"])) as pool:
            r = pool.map(one_track, [(o, [(f"r{x}", F, x, lateset) for x in grid], 10, 9) for o in D["offs"]], chunksize=1)
        pickle.dump(r, open(P, "wb"))
    inj = pickle.load(open(P, "rb"))
    out = {}
    early = [i for i, x in enumerate(v["visit"]) if x in ("66299", "66302", "66305")]
    il = v["visit"].index(late)

    def early_ratio(w):
        e = [w["visit"].index(x) for x in ("66299", "66302", "66305") if x in w["visit"]]
        Ci = np.linalg.inv(w["C"][np.ix_(e, e)])
        fe = float((Ci @ w["f"][e]).sum() / Ci.sum())
        j = w["visit"].index(late)
        return fe, Ci.sum()**-0.5, w["f"][j], w["C"][j, j]**.5
    fe, se, fl, sl = early_ratio(v)
    infl = R["ratio"]["inflation"]
    xs = np.arange(-1, 3, 0.001)
    dc = ratio_profile(np.array([fe, fl]), np.diag([se**2, sl**2]) * infl**2, xs)
    out["ratio_vs_early_mean"] = dict(f_early=fe, sig_early=float(se), r=fl / fe, ci95=limits(xs, dc), ci68=limits(xs, dc, 1.0))
    r0, r1 = fl / f[0], fl / fe
    tab = []
    allr = {x: [] for x in grid}
    alle = {x: [] for x in grid}
    for o, m0, rec in inj:
        for lab, _, x, mm in rec:
            if mm is None:
                continue
            w = es.visits(mm, g)
            c = contrast(w, ref, late)
            if c is None:
                continue
            allr[x].append(c[0][1] / c[0][0])
            q = early_ratio(w)
            alle[x].append(q[2] / q[0])
    for x, d in list(R["injections"].items()):
        pass
    for lab, st, obs in (("versus_66305", allr, r0), ("versus_early_mean", alle, r1)):
        T = []
        for x in grid:
            z = np.array(st[x])
            T.append((x, len(z), float(z.mean()), float(z.std()), float((z <= obs).mean()), float((z >= obs).mean())))
        # normal model of the estimator with mean and width linear in the true ratio
        A = np.array(T)
        pm, ps = np.polyfit(A[:, 0], A[:, 2], 1), np.polyfit(A[:, 0], A[:, 3], 1)
        x = np.linspace(0, 1.5, 15001)
        t = (obs - np.polyval(pm, x)) / np.polyval(ps, x)
        ok = np.abs(t) < 1.96
        o1 = np.abs(t) < 1
        out[f"injection_calibrated_{lab}"] = dict(observed=float(obs), table=[dict(true=a_, n=n, mean=mu, sd=sd, frac_le_obs=lo, frac_ge_obs=hi) for a_, n, mu, sd, lo, hi in T], recovery_slope=float(pm[0]), best=float(x[np.abs(t).argmin()]), ci95=[float(x[ok].min()), float(x[ok].max())], ci68=[float(x[o1].min()), float(x[o1].max())],
                                                    p_true_ratio_ge_0p5=float(norm.cdf((obs - np.polyval(pm, 0.5)) / np.polyval(ps, 0.5))), p_constant=float(norm.cdf((obs - np.polyval(pm, 1.0)) / np.polyval(ps, 1.0))))
    # light-curve families on the 16 single exposures (integrated over the shutter); shape and period are not determined, the list shows what is allowed
    ok = v["ok"]
    t = (m["mid"][ok] - m["mid"][ok].min()) * 24
    y = m["flux"][ok]
    S = m["cov"][np.ix_(ok, ok)] + np.eye(len(ok)) * (g["cal_exp"] * v["fbar"])**2
    Si = np.linalg.inv(S)

    def chi(tpl):
        A = (y @ Si @ tpl) / (tpl @ Si @ tpl)
        r = y - A * tpl
        return float(r @ Si @ r)
    M = {"constant": dict(chi2=chi(np.ones(len(t))), free=1)}
    b = np.array([(chi(np.asarray(relative_flux("drop", t, 560.52 / 3600, 1, tb, dm))), tb, dm) for tb in np.arange(0.5, 12, 0.25) for dm in np.arange(0.1, 5, 0.1)])
    M["single drop"] = dict(chi2=float(b[:, 0].min()), free=3, at=dict(time_h=float(b[b[:, 0].argmin(), 1]), dm=float(b[b[:, 0].argmin(), 2])))
    ln = [chi(np.maximum(1 - k * t / t.max(), 0)) for k in np.linspace(-1, 1.3, 231)]
    M["linear trend"] = dict(chi2=float(min(ln)), free=2)
    ph = np.arange(0, 1, 1 / 48)
    for k in ("sin", "double", "eclipse"):
        L = []
        for Pn in np.concatenate([np.arange(2, 12, 0.05), np.arange(12, 60, 0.5)]):
            c = min(((chi(z), dm) for dm in (0.5, 1, 1.5, 2, 3, 4) for z in relative_flux(k, np.broadcast_to(t, (len(ph), len(t))), 560.52 / 3600, Pn, ph[:, None, None], dm)), key=lambda q: q[0])
            L.append((c[0], Pn, c[1]))
        L = np.array(L)
        q = L[:, 0] < L[:, 0].min() + 4
        P_ = L[q, 1]
        br = np.where(np.diff(P_) > 0.6)[0]
        seg = [[float(s[0]), float(s[-1])] for s in np.split(P_, br + 1)]
        M[k] = dict(chi2=float(L[:, 0].min()), free=4, at=dict(period_h=float(L[L[:, 0].argmin(), 1]), dm=float(L[L[:, 0].argmin(), 2])), periods_within_dchi2_4=seg[:40])
    out["light_curve_families"] = dict(n_points=len(t), models=M)
    s = D["maps"][late]
    sn = s[:, :, 0] / s[:, :, 1]
    k = np.unravel_index(np.nanargmax(sn), sn.shape)
    out["brightest_signal_within_0.6arcsec_late"] = dict(snr=float(sn[k]), flux=float(s[k][0]), offset_east=float(D["map_grid"][k[1]]), offset_north=float(D["map_grid"][k[0]]), snr_expected_for_constant=float(F / np.nanmedian(s[:, :, 1])))
    json.dump(out, open(root / "results/p1417/supplement.json", "w"), indent=1)
    print(json.dumps(out, indent=1)[:6000])


if __name__ == "__main__":
    main()
