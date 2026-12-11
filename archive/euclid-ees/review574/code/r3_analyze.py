"""R3/R4 analysis of the DES blind scans: per-season peaks vs blanks, cross-season consistency (P2), joint scan (P3),
and only afterwards the position of Codex's claimed DES points on our LOV.

usage: python3 r3_analyze.py <lov> <rule>      e.g.  true A1
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r3_des as D    # noqa: E402

lov, rule = sys.argv[1], sys.argv[2]
S = json.load(open(os.path.join(D.RES, f"r3_scan_{lov}_{rule}.json")))
C = np.load(os.path.join(D.WORK, f"curves_{lov}_{rule}.npz"))
out = dict(lov=lov, rule=rule, seasons={}, pairs={})


def consistent(a, b):
    return abs(a["s"] - b["s"]) < 3 * np.hypot(a["sig_s"], b["sig_s"])


for se, r in S["seasons"].items():
    bl = [b for b in r["blanks"] if b]
    q95 = float(np.percentile([b["snr"] for b in bl], 95)) if bl else None
    pk = r.get("peak")
    p_exceed = float(np.mean([b["snr"] >= pk["snr"] for b in bl])) if (pk and bl) else None
    out["seasons"][se] = dict(peak=pk, blank_q95=q95, blank_median=float(np.median([b["snr"] for b in bl])) if bl else None,
                              p_blank_ge_peak=p_exceed, n_blank=len(bl), frac_usable=r.get("frac_s_usable"),
                              arcsec_per_sigma=r["arcsec_per_sigma"])
    print(f"{se}: peak {pk and round(pk['snr'], 2)} at s={pk and round(pk['s'], 3)}  usable {r.get('frac_s_usable', 0):.2f}  "
          f"blank median {out['seasons'][se]['blank_median']} q95 {q95}  P(blank>=peak) {p_exceed}")

seas = [se for se in S["seasons"] if S["seasons"][se].get("peak")]
for i, a in enumerate(seas):
    for b in seas[i + 1:]:
        pa, pb = S["seasons"][a]["peak"], S["seasons"][b]["peak"]
        ba = [x for x in S["seasons"][a]["blanks"] if x]
        bb = [x for x in S["seasons"][b]["blanks"] if x]
        chance = float(np.mean([consistent(x, y) for x in ba for y in bb])) if ba and bb else None
        out["pairs"][f"{a}-{b}"] = dict(ds=pa["s"] - pb["s"], tol=3 * float(np.hypot(pa["sig_s"], pb["sig_s"])),
                                        consistent=bool(consistent(pa, pb)), chance_blank=chance)
        print(f"  {a}-{b}: ds={pa['s'] - pb['s']:+.4f} tol {out['pairs'][f'{a}-{b}']['tol']:.4f} "
              f"consistent={consistent(pa, pb)}  blank chance {chance}")

# P3 joint scan on a common s grid
grid = np.arange(-D.S_MAX, D.S_MAX, 0.0005)
num = np.zeros_like(grid); den = np.zeros_like(grid)
for se in S["seasons"]:
    if f"{se}_s" not in C:
        continue
    s = C[f"{se}_s"]; n = np.nan_to_num(C[f"{se}_num"]); d = np.nan_to_num(C[f"{se}_den"])
    snr = C[f"{se}_snr"]
    d = np.where(np.isfinite(snr), d, 0); n = np.where(np.isfinite(snr), n, 0)
    # season curves are much finer in s for slow-scale seasons; take the value at the nearest s
    k = np.clip(np.searchsorted(s, grid), 0, len(s) - 1)
    num += n[k]; den += d[k]
with np.errstate(all="ignore"):
    joint = num / np.sqrt(den)
kj = int(np.nanargmax(joint))
out["joint_peak"] = dict(s=float(grid[kj]), snr=float(joint[kj]))
print("joint peak", out["joint_peak"])

# ---- only now: where do Codex's claimed DES points fall on our LOV?
obs = json.load(open(os.path.join(D.RES, "r2_obs.json")))
cl = [o for o in obs if o["owner"] == "codex" and o["site"] == "decam"]
s_nodes, ra, de = D.lov_track(os.path.join(D.RES, "r3_lov.json" if lov == "true" else f"r3_lov_{lov}.json"),
                              [o["tdb"] for o in cl])
from scipy.interpolate import CubicSpline   # noqa: E402
f = np.linspace(-D.S_MAX - 0.4, D.S_MAX + 0.4, 200001)
out["codex_on_lov"] = []
for j, o in enumerate(cl):
    R = CubicSpline(s_nodes, ra[:, j])(f); De = CubicSpline(s_nodes, de[:, j])(f)
    d = np.hypot((R - o["ra"]) * np.cos(np.radians(o["dec"])), De - o["dec"]) * 3600
    k = int(np.argmin(d))
    se = o["epoch"]
    val = None
    if f"{se}_s" in C:
        ss = C[f"{se}_s"]; kk = int(np.argmin(np.abs(ss - f[k])))
        win = slice(max(kk - 3, 0), kk + 4)
        val = float(np.nanmax(C[f"{se}_snr"][win])) if np.isfinite(C[f"{se}_snr"][win]).any() else None
    out["codex_on_lov"].append(dict(src=o["src"], epoch=se, s=float(f[k]), perp_arcsec=float(d[k]), our_season_snr_there=val))
    print(f"  Codex {o['src'][:40]:40} s={f[k]:+.4f}  perp {d[k]:.2f}\"  our {se} S/N there {val}")
json.dump(out, open(os.path.join(D.RES, f"r3_analysis_{lov}_{rule}.json"), "w"), indent=1)
