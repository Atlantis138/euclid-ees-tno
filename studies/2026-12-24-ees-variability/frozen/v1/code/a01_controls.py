"""Summaries of empty tracks and constant-source injections: bias, pull width, tails, chi2 calibration."""
import argparse
import json
import pickle
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import chi2, kstest

import ees_stats as es


def load(work, tag, names=None):
    R = []
    for p in sorted((Path(work) / "controls" / tag).glob("*.pkl")):
        if names is None or p.stem in names:
            R += pickle.load(open(p, "rb"))["recs"]
    return R


def width(z):
    z = z[np.isfinite(z)]
    a, b = np.percentile(z, [15.865, 84.135])
    return dict(n=int(len(z)), mean=round(float(z.mean()), 3), median=round(float(np.median(z)), 3), hw68=round(float((b - a) / 2), 3), std=round(float(z.std()), 3),
                f3=round(float((np.abs(z) > 3).mean()), 5), f4=round(float((np.abs(z) > 4).mean()), 5), hi4=int((z > 4).sum()), lo4=int((z < -4).sum()))


def collect(R, g, key):
    """key None = empty track, else magnitude of the injection. Returns per-visit and per-object tables."""
    V, O = [], []
    for k, r in enumerate(R):
        if key is None:
            m, F = r["empty"], 0.0
        else:
            q = [x for x in r["inj"] if x["mag"] == key]
            if not q or q[0]["m"] is None:
                continue
            m, F = q[0]["m"], q[0]["flux"]
        v = es.visits(m, g, fbar=None)
        n = len(v["f"])
        for j in range(n):
            V.append([k, v["f"][j] - F, v["C"][j, j]**.5, v["n"][j], v["chi_in"][j], F])
        if n >= 3:
            Q, mu, s, d = es.constant_fit(v)
            p = es.pairs(v)
            O.append([k, Q, d, mu / F if F else mu / s, s / F if F else 0, *[es.window_mean(p, w) for w in es.WINDOWS]])
    return np.array(V), np.array(O)


def report(R, g, keys):
    out = {}
    for key in keys:
        V, O = collect(R, g, key)
        d = dict(visit=width(V[:, 1] / V[:, 2]), sigma_uJy=round(float(np.median(V[:, 2])), 5))
        if key is not None:
            d["mean_ratio"] = round(float(1 + np.average(V[:, 1] / V[:, 5])), 4)
            d["median_object_ratio"] = round(float(np.median(O[:, 3])), 4)
        p = chi2.sf(O[:, 1], O[:, 2])
        d["object"] = dict(n=len(O), p05=round(float((p < .05).mean()), 4), p01=round(float((p < .01).mean()), 4), p001=round(float((p < .001).mean()), 5), Q_dof=round(float(O[:, 1].sum() / O[:, 2].sum()), 3))
        d["window_mean"] = [round(float(np.nanmean(O[:, 5 + i])), 3) for i in range(len(es.WINDOWS))]
        nin = V[:, 3] > 1
        d["chi_in_dof"] = round(float(V[nin, 4].sum() / (V[nin, 3] - 1).sum()), 3)
        out["empty" if key is None else f"{key}"] = d
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--mags", default="24.5,25.5,26.3")
    ap.add_argument("--gate", default="{}")
    a = ap.parse_args()
    g = dict(chi_max=1e9, flag_reject=0, stat_max=1e9, sky_max=1e9, ntemp_min=0, cal_exp=0.008, cal_visit=0.003)
    g.update(json.loads(a.gate))
    R = load(a.work, a.tag)
    print(len(R), "tracks")
    for k, v in report(R, g, [None] + [float(x) for x in a.mags.split(",") if x]).items():
        print(k, json.dumps(v))
