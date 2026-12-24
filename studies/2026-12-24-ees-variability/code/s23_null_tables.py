"""Flat tables of the control experiments: null_checks.csv (empty tracks), injections.csv (constant injections), both with one row per track."""
import argparse
import csv
import pickle
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import chi2

import ees_stats as es

root = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--work", type=Path, required=True)
a = ap.parse_args()
g = yaml.safe_load(open(root / "config/config.yaml"))["gate"]


def row(m):
    v = es.visits(m, g)
    n = len(v["f"])
    if n < 3:
        return dict(n_visits=n, n_exposures=len(v["ok"]))
    Q, mu, s, d = es.constant_fit(v)
    return dict(n_visits=n, n_exposures=len(v["ok"]), mean_flux_uJy=mu, sigma_uJy=s, Q=Q, dof=d, p_chi2=float(chi2.sf(Q, d)), max_abs_pull=float(np.max(np.abs(v["f"] - (0 if False else mu)) / np.diag(v["C"])**.5)), T_3_5h=es.window_mean(es.pairs(v), (3, 5)))


N, I = [], []
for tag, setname in (("dev1", "development"), ("hold", "holdout"), ("matched", "matched to the object flux")):
    for p in sorted((a.work / "controls" / tag).glob("*.pkl")):
        for k, r in enumerate(pickle.load(open(p, "rb"))["recs"]):
            b = dict(set=setname, field=p.stem, track=k, offset_east_arcsec=round(r["off"][0], 3), offset_north_arcsec=round(r["off"][1], 3))
            if tag != "matched":
                N.append({**b, **row(r["empty"])})
            for x in r["inj"]:
                I.append({**b, "true_flux_uJy": x["flux"], "true_vis_mag": 23.9 - 2.5 * np.log10(x["flux"]), **({"status": "motion fit failed"} if x["m"] is None else {"status": "ok", **row(x["m"])})})
for nm, R in (("null_checks.csv", N), ("injections.csv", I)):
    keys = list(dict.fromkeys(k for r in R for k in r))
    with open(root / "results" / nm, "w", newline="") as f:
        w = csv.DictWriter(f, keys, lineterminator="\n")
        w.writeheader()
        w.writerows([{k: (f"{x:.5g}" if isinstance(x, (float, np.floating)) else x) for k, x in r.items()} for r in R])
    print(nm, len(R))
