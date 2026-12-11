"""A2 (post hoc, declared in R3_PROTOCOL.md after the A1 result): M = max_s min_season S/N(s) over DES 2016/2017/2018,
calibrated with random triples of blank curves and with the four wrong-orbit LOVs."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r3_des as D    # noqa: E402

SE = ["2016", "2017", "2018"]
G = np.arange(-D.S_MAX, D.S_MAX, 0.001)
SCR = os.path.dirname(D.WORK)


def on_grid(s, snr):
    k = np.clip(np.searchsorted(s, G), 1, len(s) - 1)
    # nearest neighbour; correlation length in s is >= 0.01 in every season
    k = np.where(np.abs(s[k - 1] - G) < np.abs(s[k] - G), k - 1, k)
    v = snr[k]
    return np.where(np.isfinite(v), v, -np.inf)


def M(curves):
    m = np.min(np.array(curves), axis=0)
    k = int(np.argmax(m))
    return float(m[k]), float(G[k])


out = {}
C = np.load(os.path.join(SCR, "curves_true_A1.first.npz"))
grids = {se: C[f"{se}_s"] for se in SE}
tc = [on_grid(grids[se], C[f"{se}_snr"]) for se in SE]
out["true"] = dict(zip(("M", "s"), M(tc)))
kk = np.argmin(np.abs(G - 2.1665))
out["true_at_codex_s"] = float(np.max(np.min(np.array(tc), 0)[kk - 5:kk + 6]))
print("true LOV: M=%.2f at s=%.4f ; at Codex s: %.2f" % (out["true"]["M"], out["true"]["s"], out["true_at_codex_s"]))

B = np.load(os.path.join(D.WORK, "blankcurves_true_A1.npz"))
bc = {se: np.array([on_grid(grids[se], b) for b in B[se]]) for se in SE}
rng = np.random.default_rng(20261215)
n = [len(bc[se]) for se in SE]
Ms = []
for _ in range(20000):
    idx = [rng.integers(k) for k in n]
    Ms.append(M([bc[se][i] for se, i in zip(SE, idx)])[0])
Ms = np.array(Ms)
out["blank"] = dict(n_triples=len(Ms), median=float(np.median(Ms)), q95=float(np.percentile(Ms, 95)),
                    q99=float(np.percentile(Ms, 99)), p_ge_true=float(np.mean(Ms >= out["true"]["M"])),
                    p_ge_codex_s_value=float(np.mean(Ms >= out["true_at_codex_s"])))
# same-index triples too (same sky shift in all seasons, also independent sky)
Ms2 = np.array([M([bc[se][i] for se in SE])[0] for i in range(min(n))])
out["blank_same_index"] = dict(n=len(Ms2), p_ge_true=float(np.mean(Ms2 >= out["true"]["M"])), median=float(np.median(Ms2)))
print("blank triples:", out["blank"], "\nsame-index:", out["blank_same_index"])

out["wrong"] = {}
for t in D.WRONG:
    p = os.path.join(D.WORK, f"curves_{t}_A1.npz")
    if not os.path.exists(p):
        continue
    W = np.load(p)
    wc = [on_grid(W[f"{se}_s"], W[f"{se}_snr"]) for se in SE]
    m, s = M(wc)
    out["wrong"][t] = dict(M=m, s=s, season_max={se: float(np.nanmax(W[f"{se}_snr"])) for se in SE})
    print("wrong", t, out["wrong"][t])
json.dump(out, open(os.path.join(D.RES, "r3_posthoc_A2.json"), "w"), indent=1)
