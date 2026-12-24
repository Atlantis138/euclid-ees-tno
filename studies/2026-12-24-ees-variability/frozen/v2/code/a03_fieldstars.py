"""Repeatability of real constant sources (field stars) measured like targets, and PSF/aperture consistency."""
import json
import pickle
import sys

import numpy as np

import ees_stats as es
from a01_controls import width
from scipy.stats import chi2

g = dict(chi_max=3, flag_reject=0, stat_max=0.2, sky_max=1e9, ntemp_min=0, cal_exp=0.0, cal_visit=0.0, info_min=0.8, partial_scale=1.0)
if len(sys.argv) > 2:
    g.update(json.loads(sys.argv[2]))
L = pickle.load(open(sys.argv[1], "rb"))
print(len(L), "stars")
rows = []
for k, s in enumerate(L):
    v = es.visits(s["m"], g)
    if len(v["f"]) < 3:
        continue
    Q, mu, sm, d = es.constant_fit(v)
    e = np.diag(v["C"])**.5
    # pull of each visit against the mean of the others
    for j in range(len(v["f"])):
        o = np.arange(len(v["f"])) != j
        w = 1 / e[o]**2
        m = (v["f"][o] * w).sum() / w.sum()
        rows.append([k, 23.9 - 2.5 * np.log10(max(mu, 1e-4)), (v["f"][j] - m) / np.sqrt(e[j]**2 + 1 / w.sum()), v["f"][j] / m - 1, e[j] / mu, Q, d, j, v["n"][j]])
r = np.array(rows)
print("bin  n_stars  pull-width  tail>4  frac scatter  median err  Q/dof  p<.05")
for lo, hi in [(22, 22.5), (22.5, 23), (23, 23.5), (23.5, 24), (24, 24.5), (24.5, 25), (25, 25.5), (25.5, 26.2)]:
    q = (r[:, 1] >= lo) & (r[:, 1] < hi)
    if q.sum() < 20:
        continue
    f = q & (r[:, 7] == 0)
    x = width(r[q, 2])
    a, b = np.percentile(r[q, 3], [15.87, 84.13])
    sys_ = np.sqrt(max(0, ((b - a) / 2)**2 - np.median(r[q, 4])**2 * 1.25))
    print(lo, hi, int(f.sum()), x["hw68"], x["std"], x["f4"], round((b - a) / 2, 4), round(float(np.median(r[q, 4])), 4), "implied floor", round(float(sys_), 4), "Q/dof", round(float(np.median(r[f, 5] / r[f, 6])), 2), "p<.05", round(float((chi2.sf(r[f, 5], r[f, 6]) < 0.05).mean()), 3))
