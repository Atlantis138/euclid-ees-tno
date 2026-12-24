"""Exposure-level structure function: physical variation must vanish at short lags, photometric errors need not.

EXPLORATORY (written after the first look at the sample). S2(lag) = mean over objects of mean[(fi - fj)^2 - Vij] / F^2 from single exposures,
same-visit pairs (0.3-0.9 h) to 18 h. The same for the matched constant injections and for field stars (static targets, same engine).
Output: results/structure_exposure.csv, figures/fig5_structure.png
"""
import argparse
import csv
import pickle
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import yaml

import ees_stats as es
from ees_geom import rows
from ees_plot import AQUA, BLUE, INK2, ORANGE, plt

root = Path(__file__).resolve().parents[1]
BINS = [(0.2, 0.4), (0.4, 0.75), (0.75, 1.1), (1.1, 3.0), (3.0, 4.5), (4.5, 6.5), (6.5, 8.5), (8.5, 11), (11, 14), (14, 18)]


def curve(m, g):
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
    x = ((m["flux"][ok][i] - m["flux"][ok][j])**2 - (S[i, i] + S[j, j] - 2 * S[i, j])) / mu**2
    out = np.full(len(BINS), np.nan)
    for k, (a, b) in enumerate(BINS):
        q = (lag >= a) & (lag < b)
        if q.any():
            out[k] = x[q].mean()
    return 23.9 - 2.5 * np.log10(mu), out


def one(a):
    n, work, g = a
    r = curve(pickle.load(open(work / "targets" / f"{n}.pkl", "rb"))["main"], g)
    I = []
    p = work / "controls/matched" / f"{n}.pkl"
    if p.exists():
        for t in pickle.load(open(p, "rb"))["recs"]:
            for x in t["inj"]:
                if x["m"] is not None:
                    c = curve(x["m"], g)
                    if c:
                        I.append(c[1])
    return n, r, I


def summ(X, rng):
    X = np.array(X)
    R = []
    for k in range(len(BINS)):
        x = X[:, k]
        x = x[np.isfinite(x)]
        if len(x) < 10:
            R.append((len(x), np.nan, np.nan, np.nan))
            continue
        b = x[rng.integers(0, len(x), (5000, len(x)))].mean(1)
        R.append((len(x), x.mean(), *np.percentile(b, [2.5, 97.5])))
    return np.array(R)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    g = yaml.safe_load(open(root / "config/config.yaml"))["gate"]
    info = {r["target"]: r for r in rows("targets.csv")}
    rng = np.random.default_rng(25)
    with Pool(4) as p:
        Z = p.map(one, [(n, a.work, g) for n in info if info[n]["role"] == "PRIMARY"], chunksize=8)
    T = {"observed, batch A": [r[1] for n, r, I in Z if r]}
    T["constant injections"] = [np.nanmean(I, 0) for n, r, I in Z if r and len(I) >= 3]
    st = pickle.load(open(a.work / "controls/fieldstars.pkl", "rb"))
    s = [curve(x["m"], {**g, "ntemp_min": 0}) for x in st]
    T["field stars, VIS 24-25.8"] = [c[1] for c in s if c and 24 <= c[0] < 25.8]
    for lo, hi in ((0, 25), (25, 25.5), (25.5, 26.5)):
        T[f"observed, VIS {lo}-{hi}"] = [r[1] for n, r, I in Z if r and lo <= r[0] < hi]
    S = {k: summ(x, rng) for k, x in T.items()}
    with open(root / "results/structure_exposure.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("sample lag_lo_h lag_hi_h n_objects S2 lo95 hi95 rms_relative".split())
        for k, R in S.items():
            for (x, y), r in zip(BINS, R):
                w.writerow([k, x, y, int(r[0]), *[f"{q:.5g}" for q in r[1:]], f"{np.sqrt(max(r[1], 0) / 2):.4f}"])
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4), gridspec_kw=dict(wspace=0.2))
    c = np.array([np.sqrt(x * y) for x, y in BINS])
    for k, col, dx in (("observed, batch A", BLUE, 1), ("constant injections", INK2, 0.96), ("field stars, VIS 24-25.8", ORANGE, 1.04)):
        R = S[k]
        ax[0].errorbar(c * dx, R[:, 1], yerr=[R[:, 1] - R[:, 2], R[:, 3] - R[:, 1]], fmt="o-", color=col, ms=6, mec="white", lw=1.4, elinewidth=1.4, label=f"{k} ({len(T[k])})")
    for (k, col) in zip([q for q in S if q.startswith("observed, VIS")], ["#0e3d7e", "#2370cd", "#84b9f3"]):
        R = S[k]
        ax[1].errorbar(c, R[:, 1], yerr=[R[:, 1] - R[:, 2], R[:, 3] - R[:, 1]], fmt="o-", color=col, ms=6, mec="white", lw=1.4, elinewidth=1.4, label=f"{k[10:]} ({len(T[k])})")
    for x, t in zip(ax, ("Variation against time between exposures", "By brightness, observed")):
        x.axhline(0, color="#9a9a9a", lw=1), x.set_xscale("log"), x.set_xticks([0.3, 0.6, 1, 2, 4, 8, 16], ["0.3", "0.6", "1", "2", "4", "8", "16"]), x.minorticks_off(), x.set_xlabel("time between exposures (h)"), x.set_title(t, pad=36)
        x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    ax[0].set_ylabel("squared relative flux difference\nminus error variance")
    fig.savefig(root / "figures/fig5_structure.png")
    for k, R in S.items():
        print(k, len(T[k]), " ".join(f"{r[1]:.4f}[{r[2]:.4f},{r[3]:.4f}]" for r in R))


if __name__ == "__main__":
    main()
