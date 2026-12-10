"""D14 (exploratory): symmetric single-frame outlier rejection, applied identically to real and blank tracks."""
import json, collections
import numpy as np
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import WORK, DATA
S = WORK + "/"
r = json.load(open(S + "nisp_blank_pilot.json"))
N = json.load(open(DATA + "/nisp_phase1.json"))["targets"]
P = {t["name"]: t for t in json.load(open(DATA + "/page1.json"))["tracks"]}
cnt = collections.Counter()

def comb_obs(frames, k):
    out = {}
    for b in "YJH":
        ms = [q for q in frames if q.get("band") == b and "flux_e" in q]
        if not ms: continue
        cnt[len(ms)] += 1
        F = np.array([q["flux_e"] for q in ms]); E = np.array([q["err_e"] for q in ms])
        if k and len(ms) >= 3:
            keep = []
            for i in range(len(ms)):
                o = np.delete(F, i); med = np.median(o)
                s = np.sqrt(E[i] ** 2 + (1.2533 * np.median(np.delete(E, i))) ** 2 / len(o))
                keep.append(abs(F[i] - med) / s < k)
            keep = np.array(keep)
            F, E = F[keep], E[keep]
        w = 1 / E ** 2
        out[b] = (float((w * F).sum() / w.sum()), float(1 / np.sqrt(w.sum())), float(np.mean([q["zpab"] for q in ms])))
    return out

def track(obsd, k):
    acc = collections.defaultdict(list)
    for o in obsd.values():
        for b, (F, E, zp) in comb_obs(o["per_frame"], k).items():
            f = 10 ** (-0.4 * (zp - 23.9)); acc[b].append((F * f, E * f))
    res = {}
    for b, L in acc.items():
        f = np.array([x[0] for x in L]); s = np.array([x[1] for x in L]); w = 1 / s ** 2
        res[b] = float((w * f).sum() / w.sum() / (1 / np.sqrt(w.sum())))
    return res

best = lambda x: max(x.values()) if x else np.nan
for k in (None, 5, 4, 3):
    bl = {lab: best(track(v, k)) for lab, v in r["raw"].items()}
    re = {n: best(track(N[n], k)) for n in r["real"]}
    allb = np.array([s for lab, v in r["raw"].items() for s in track(v, k).values()])
    line = f"clip {k}: blank {sum(x>=5 for x in bl.values())}/{len(bl)} real {sum(x>=5 for x in re.values())}/{len(re)}  blank band S/N 95%={np.percentile(allb,95):.1f} 99%={np.percentile(allb,99):.1f} |"
    for lo, hi in ((23.5, 25.0), (25.0, 25.5), (25.5, 26.0), (26.0, 26.7)):
        nm = [n for n in re if lo <= P[n]["vis"] < hi]
        bb = [bl[f"{n}#{j}"] for n in nm for j in range(2) if f"{n}#{j}" in bl]
        line += f" {lo}: {sum(re[n]>=5 for n in nm)}/{len(nm)} vs {sum(x>=5 for x in bb)}/{len(bb)};"
    print(line)
print("frames per obs-band:", sorted(cnt.items())[:8])

def track2(obsd, k):
    t = track(obsd, k)
    return {b: v for b, v in t.items() if np.isfinite(v)}
print("--- two-band criteria ---")
for k in (None, 5):
    for thr, nb in ((5, 1), (4, 2), (5, 2), (3, 3)):
        crit = lambda x: sum(v >= thr for v in x.values()) >= nb
        bl = {lab: crit(track2(v, k)) for lab, v in r["raw"].items()}
        re = {n: crit(track2(N[n], k)) for n in r["real"]}
        line = f"clip {k}, >= {nb} band(s) S/N>={thr}: blank {sum(bl.values())}/{len(bl)} real {sum(re.values())}/{len(re)} |"
        for lo, hi in ((23.5, 25.0), (25.0, 25.5), (25.5, 26.0), (26.0, 26.7)):
            nm = [n for n in re if lo <= P[n]["vis"] < hi]
            bb = [bl[f"{n}#{j}"] for n in nm for j in range(2) if f"{n}#{j}" in bl]
            line += f" {lo}: {sum(re[n] for n in nm)}/{len(nm)} vs {sum(bb)}/{len(bb)};"
        print(line)
