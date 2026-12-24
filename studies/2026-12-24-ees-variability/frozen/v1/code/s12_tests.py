"""Population test, per-object test, selection-conditioned nulls. Protocol Sections 5, 6 and 9.

--pseudo K treats the K-th matched/holdout injection of every object as the observation (blind self-test on constant sources).
Outputs (results/): visit_flux.csv, targets_stats.csv, population.json, lag_summary.csv, tests.pkl (work)
"""
import argparse
import csv
import json
import pickle
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import chi2, false_discovery_control

import ees_stats as es
from ees_geom import rows

FB = (25.25, 25.9)                         # flux classes of the residual pool (VIS mag)
mag = lambda f: 23.9 - 2.5 * np.log10(np.maximum(f, 1e-6))
F50 = 10**(-0.4 * (26.49 - 23.9))           # published 50 % depth of the Phase 1 stacks


def load_all(work, conf, ctag, pseudo=None):
    g = conf["gate"]
    info = {r["target"]: r for r in rows("targets.csv")}
    obs, inj = {}, {}
    for n in info:
        p = work / "controls" / ctag / f"{n}.pkl"
        I = []
        if p.exists():
            for r in pickle.load(open(p, "rb"))["recs"]:
                for x in r["inj"]:
                    if x["m"] is not None:
                        v = es.visits(x["m"], g)
                        v["F"] = x["flux"]
                        I.append(v)
        if pseudo is None:
            q = work / "targets" / f"{n}.pkl"
            if q.exists():
                obs[n] = es.visits(pickle.load(open(q, "rb"))["main"], g)
        elif len(I) > pseudo:
            obs[n] = I.pop(pseudo)
        inj[n] = I
    return info, obs, inj


def tstat(v, w, cap=16.0, need=None, mask=None):
    """Per-object mean of min(z2, cap) over pairs in the lag window. need: minimum exposures per visit."""
    if len(v["f"]) < 2:
        return np.nan
    p = es.pairs(v)
    q = (p["lag"] > w[0]) & (p["lag"] <= w[1])
    if need:
        q &= (v["n"][p["i"]] >= need) & (v["n"][p["j"]] >= need)
    if mask is not None:
        q &= mask(v, p)
    if not q.any():
        return np.nan
    return float(np.minimum(p["z2"][q], cap).mean() if cap else p["z2"][q].mean())


def population(names, obs, inj, w, rng, conf, cap=16.0, need=None, mask=None, drop_top=0.0, blocks=None):
    T, I, use = [], [], []
    for n in names:
        if n not in obs:
            continue
        t = tstat(obs[n], w, cap, need, mask)
        s = np.array([tstat(v, w, cap, need, mask) for v in inj[n]])
        s = s[np.isfinite(s)]
        if np.isfinite(t) and len(s) >= 3:
            T.append(t), I.append(s), use.append(n)
    if len(T) < 10:
        return dict(n=len(T))
    T = np.array(T)
    E0 = np.array([s.mean() for s in I])
    d = T - E0
    if drop_top:
        k = int(np.ceil(drop_top * len(d)))
        o = np.argsort(d)
        q = np.sort(o[:-k])
        T, E0, d, I, use = T[q], E0[q], d[q], [I[i] for i in q], [use[i] for i in q]
    B = conf["pair_test"]["n_catalogues"]
    sim = np.zeros(B)
    for s in I:
        sim += s[rng.integers(0, len(s), B)]
    sim /= len(I)
    if drop_top:                                  # the null loses its own top objects in the same way
        M = np.array([s[rng.integers(0, len(s), 2000)] for s in I]) - E0[:, None]
        k = int(np.ceil(drop_top * len(I)))
        sim = np.sort(M, axis=0)[:-k].mean(0) + E0.mean()
    D = float(d.mean())
    bs = d[rng.integers(0, len(d), (conf["pair_test"]["n_bootstrap"], len(d)))].mean(1)
    out = dict(n=len(d), T_obs=float(T.mean()), T_null=float(E0.mean()), D=D, D_ci95=[float(v) for v in np.percentile(bs, [2.5, 97.5])],
               null_sd=float(sim.std()), p_one_sided=float((1 + (sim >= T.mean()).sum()) / (1 + len(sim))), pairs=int(sum(((x := es.pairs(obs[n])["lag"]) > w[0]).astype(int) @ (x <= w[1]).astype(int) for n in use)),
               frac_objects_above_null95=float(np.mean([t > np.percentile(s, 95) for t, s in zip(T, I)])))
    if blocks is not None:
        for nm, lab in blocks.items():
            L = np.array([lab[n] for n in use])
            U = np.unique(L)
            S = np.array([d[L == u].sum() for u in U])
            N = np.array([(L == u).sum() for u in U])
            k = rng.integers(0, len(U), (conf["pair_test"]["n_bootstrap"], len(U)))
            out[f"D_ci95_{nm}"] = [float(v) for v in np.percentile(S[k].sum(1) / N[k].sum(1), [2.5, 97.5])] + [len(U)]
    return out


def pool_of(inj):
    """Standardised residuals of constant injections by (exposures per visit, flux class)."""
    P = {}
    for L in inj.values():
        for v in L:
            fc = int(np.digitize(mag(v["F"]), FB))
            for j in range(len(v["f"])):
                P.setdefault((min(int(v["n"][j]), 4), fc), []).append((v["f"][j] - v["F"]) / v["C"][j, j]**.5)
    return {k: np.array(x) for k, x in P.items()}


def draw(pool, ns, fc, rng, N, h=0.3):
    z = np.zeros((N, len(ns)))
    for j, n in enumerate(ns):
        k = (min(int(n), 4), fc)
        a = pool.get(k)
        if a is None or len(a) < 200:
            a = np.concatenate([x for q, x in pool.items() if q[1] == fc])
        c = a.mean()
        z[:, j] = c + ((a[rng.integers(0, len(a), N)] - c) + h * rng.standard_normal(N)) / np.sqrt(1 + h * h * 1 / a.var())
    return z


def qstat(F, var):
    w = 1 / var
    m = (F * w).sum(-1) / w.sum()
    return ((F - m[..., None])**2 * w).sum(-1), m


def pdet(f, s):
    """Phase 1 stack detection probability as a function of the measured visit S/N (50 % at the published depth)."""
    s50 = F50 / 0.0103
    return 0.93 / (1 + np.exp(-(f / s - s50) / 0.9))


def individual(n, v, pool, info, rng, conf, w):
    if len(v["f"]) < conf["individual"]["min_visits"]:
        return dict(status="NA", n_visits=len(v["f"]), p=1.0)
    Q, mu, sm, d = es.constant_fit(v)
    var = np.diag(v["C"])
    N = conf["individual"]["n_sim"]
    z = draw(pool, v["n"], int(np.digitize(mag(mu), FB)), rng, N)
    E = z * var**.5
    qs, _ = qstat(E, var)
    k = int((qs >= Q).sum())
    out = dict(status="tested", n_visits=len(var), Q=Q, dof=d, mu=mu, sig_mu=sm, p=(1 + k) / (1 + N), p_chi2=float(chi2.sf(Q, d)), q_crit=[float(x) for x in np.quantile(qs, [0.95, 0.99, 0.999, 1 - 1.17e-4])])
    # selection-conditioned nulls: true flux adjusted so that the conditional mean estimate equals the observed one
    D = np.array([x in info["phase1_detected_visits"].split("|") for x in v["visit"]])
    s = var**.5
    i, j = np.triu_indices(len(var), 1)
    lag = np.abs(v["t"][i] - v["t"][j]) * 24
    pw = (lag > w[0]) & (lag <= w[1])

    def cond(mode):
        m = mu
        for _ in range(4):
            F = m + E
            pd = pdet(F, s)
            if mode == "ge3":
                # P(at least 3 detections) by Poisson-binomial recursion
                b = np.zeros((N, 3))
                b[:, 0] = 1
                for q in range(len(s)):
                    b[:, 2] = b[:, 2] * (1 - pd[:, q]) + b[:, 1] * pd[:, q]
                    b[:, 1] = b[:, 1] * (1 - pd[:, q]) + b[:, 0] * pd[:, q]
                    b[:, 0] = b[:, 0] * (1 - pd[:, q])
                W = 1 - b.sum(1)
            else:
                W = np.where(D, pd, 1 - pd).prod(1)
            W = np.maximum(W, 0)
            if W.sum() <= 0:
                return np.nan, np.nan, 0
            _, mm = qstat(F, var)
            m += mu - float((mm * W).sum() / W.sum())
        z2 = np.minimum((F[:, i[pw]] - F[:, j[pw]])**2 / (var[i[pw]] + var[j[pw]]), 16).mean(1) if pw.any() else np.full(N, np.nan)
        return float(((qs >= Q) * W).sum() / W.sum() + 1 / N), float((z2 * W).sum() / W.sum()), float(W.sum()**2 / (W**2).sum())
    z0 = np.minimum((E[:, i[pw]] - E[:, j[pw]])**2 / (var[i[pw]] + var[j[pw]]), 16).mean(1) if pw.any() else np.full(1, np.nan)
    out["T_uncond"] = float(z0.mean())
    out["p_ge3"], out["T_ge3"], _ = cond("ge3")
    out["p_pattern"], out["T_pattern"], out["neff_pattern"] = cond("pattern")
    # selection-model independent shape descriptors
    out["dev_max"] = float(np.max(np.abs(v["f"] - mu) / np.sqrt(np.maximum(var - sm**2, 1e-12))))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ctag", default="matched")
    ap.add_argument("--pseudo", type=int)
    ap.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "config/config.yaml")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    conf = yaml.safe_load(open(a.config))
    rng = np.random.default_rng([conf["seed"], 12, 0 if a.pseudo is None else a.pseudo + 1])
    info, obs, inj = load_all(a.work, conf, a.ctag, a.pseudo)
    fam = {"A": [n for n in info if info[n]["role"] == "PRIMARY"], "B": [n for n in info if info[n]["role"] == "EXTENSION"]}
    W = tuple(conf["pair_test"]["window_h"])
    ra = {r["target"]: float(r["ra_deg"]) for r in rows("positions.csv")}
    bl = dict(sky={n: int(ra[n] / 0.25) for n in info}, day={n: info[n]["start_utc"][:10] for n in info})
    kept = lambda L: [n for n in L if info[n]["phase1_status"] == "kept"]
    rep = {}
    for r in rows("positions.csv"):
        rep.setdefault(r["target"], set()).add(r["visit"])
    fv = {n: set(info[n]["phase1_detected_visits"].split("|")) for n in info}
    P = {}
    P["primary_A"] = population(fam["A"], obs, inj, W, rng, conf, blocks=bl)
    P["B"] = population(fam["B"], obs, inj, W, rng, conf, blocks=bl)
    P["A_no_cap"] = population(fam["A"], obs, inj, W, rng, conf, cap=None)
    P["A_drop_top1pct"] = population(fam["A"], obs, inj, W, rng, conf, drop_top=0.01)
    P["A_kept_only"] = population(kept(fam["A"]), obs, inj, W, rng, conf)
    P["A_recovered_only"] = population([n for n in fam["A"] if n not in set(kept(fam["A"]))], obs, inj, W, rng, conf)
    P["A_multi_exposure"] = population(fam["A"], obs, inj, W, rng, conf, need=2)
    mg = {n: mag(es.constant_fit(obs[n])[1]) for n in obs if len(obs[n]["f"]) >= 2}
    for lo, hi in ((0, 25.0), (25.0, 25.5), (25.5, 26.0), (26.0, 30)):
        P[f"A_mag_{lo}_{hi}"] = population([n for n in fam["A"] if lo <= mg.get(n, 99) < hi], obs, inj, W, rng, conf)
    lagrows = []
    for f in "AB":
        for w in es.WINDOWS:
            r = population(fam[f], obs, inj, w, rng, conf)
            lagrows.append(dict(family=f, lo_h=w[0], hi_h=w[1], **{k: (json.dumps(x) if isinstance(x, list) else x) for k, x in r.items()}))
    pool = pool_of(inj)
    R = {}
    for n in info:
        if n in obs:
            R[n] = individual(n, obs[n], pool, info[n], np.random.default_rng([conf["seed"], int(n[3:]), 77]), conf, W)
    for f, L in fam.items():
        p = np.array([R[n]["p"] if n in R else 1.0 for n in L])
        for k, m in (("p_bh", "bh"), ("p_by", "by")):
            q = false_discovery_control(p, method=m)
            for n, x in zip(L, q):
                R.setdefault(n, dict(status="NA", p=1.0, n_visits=0))[k] = float(x)
        t = [n for n in L if R[n]["status"] == "tested"]
        P[f"individual_{f}"] = dict(family=len(L), tested=len(t), bh=int(sum(R[n]["p_bh"] <= conf["individual"]["bh_q"] for n in L)), by=int(sum(R[n]["p_by"] <= conf["individual"]["bh_q"] for n in L)),
                                    frac_p05=float(np.mean([R[n]["p"] < 0.05 for n in t])), frac_p01=float(np.mean([R[n]["p"] < 0.01 for n in t])), n_p001=int(sum(R[n]["p"] < 0.001 for n in t)))
        s = [n for n in t if np.isfinite(R[n]["T_uncond"])]
        P[f"selection_{f}"] = dict(T_uncond=float(np.mean([R[n]["T_uncond"] for n in s])), T_ge3=float(np.nanmean([R[n]["T_ge3"] for n in s])), T_pattern=float(np.nanmean([R[n]["T_pattern"] for n in s])))
    json.dump(P, open(a.out / "population.json", "w"), indent=1)
    with open(a.out / "lag_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, sorted({k for r in lagrows for k in r}, key=lambda k: (k not in ("family", "lo_h", "hi_h", "n", "pairs"), k)), lineterminator="\n")
        w.writeheader()
        w.writerows(lagrows)
    pickle.dump(dict(R=R, obs=obs, pool=pool, inj_n={n: len(v) for n, v in inj.items()}), open(a.out / "tests.pkl", "wb"))
    for k in ("primary_A", "B", "A_no_cap", "A_drop_top1pct", "A_multi_exposure", "individual_A", "individual_B", "selection_A", "selection_B"):
        print(k, json.dumps({q: (round(v, 4) if isinstance(v, float) else v) for q, v in P[k].items()}))


if __name__ == "__main__":
    main()
