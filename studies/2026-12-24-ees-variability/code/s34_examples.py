"""Light curves chosen for illustration (not a sample): five strong variables and one false signal removed by the checks."""
import argparse
import pickle
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml

import ees_stats as es
from ees_plot import BLUE, INK2, ORANGE

root = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--work", type=Path, required=True)
ap.add_argument("--good", nargs="*", default=["P1-267", "P1-453", "P1-352", "P1-094", "P1-415"])
ap.add_argument("--bad", default="P1-566")
a = ap.parse_args()
g = yaml.safe_load(open(root / "config/config.yaml"))["gate"]
T = pickle.load(open(root / "results/tests.pkl", "rb"))["R"]
fig, ax = plt.subplots(2, 3, figsize=(13, 6.2), gridspec_kw=dict(wspace=0.2, hspace=0.42))
for x, n in zip(ax.ravel(), a.good + [a.bad]):
    m = pickle.load(open(a.work / "targets" / f"{n}.pkl", "rb"))["main"]
    v = es.visits(m, g)
    ok, t0 = v["ok"], m["mid"].min()
    x.errorbar((m["mid"][ok] - t0) * 24, m["flux"][ok], yerr=m["var"][ok]**0.5, fmt="o", color="#9dc3f2", ms=3.5, elinewidth=1, label="single exposure")
    x.errorbar((v["t"] - t0) * 24, v["f"], yerr=np.diag(v["C"])**0.5, fmt="o", color=BLUE, ms=7.5, mec="white", elinewidth=1.8, label="visit, predicted position")
    top = max(m["flux"][ok].max(), v["f"].max())
    if n == a.bad:
        w = es.visits(pickle.load(open(a.work / "recentre" / f"{n}.pkl", "rb"))["real"], g)
        x.errorbar((w["t"] - t0) * 24 + 0.25, w["f"], yerr=np.diag(w["C"])**0.5, fmt="s", color=ORANGE, ms=6.5, mec="white", elinewidth=1.8, label="visit, position found in the image")
        x.legend(loc="lower left", fontsize=7.5)
    if n == a.good[0]:
        x.legend(loc="lower left", fontsize=7.5)
    x.axhline(T[n]["mu"], color=INK2, lw=1, ls=(0, (5, 3)))
    x.set_ylim(0, top * 1.15)
    x.set_title(f"{n}, VIS {23.9 - 2.5 * np.log10(T[n]['mu']):.1f}" + ("  (false signal)" if n == a.bad else ""), fontsize=10)
    x.set_xlabel("hours since first exposure"), x.set_ylabel("flux (µJy)")
fig.savefig(root / "figures/fig7_examples.png")
