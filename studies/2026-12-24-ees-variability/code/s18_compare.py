"""Comparison with the originally reported magnitudes (opened after the freeze; nothing is tuned on it).

Outputs: results/compare_visits.csv, results/compare_summary.json, figures/fig6_compare.png
"""
import argparse
import csv
import json
import pickle
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

import ees_stats as es
from ees_geom import rows
from ees_plot import BLUE, INK2, ORANGE, plt, ref

root = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.parse_args()
    T = pickle.load(open(root / "results/tests.pkl", "rb"))
    info = {r["target"]: r for r in rows("targets.csv")}
    G = {}
    for r in csv.DictReader(open(root / "input_package/data/compare_only.csv")):
        if r["mag"]:
            G.setdefault((r["target"], r["visit"]), []).append((float(r["mag"]), float(r["rmsMag"]) if r["rmsMag"] else np.nan))
    out, obj = [], []
    for n, v in T["obs"].items():
        d = []
        for j, vis in enumerate(v["visit"]):
            f, s = v["f"][j], v["C"][j, j]**.5
            g = G.get((n, vis))
            r = dict(target=n, batch=info[n]["batch"], visit=vis, flux_uJy=f, sigma_uJy=s, vis_mag=23.9 - 2.5 * np.log10(f) if f > 0 else np.nan, n_reported=len(g) if g else 0, mag_reported=float(np.median([q[0] for q in g])) if g else np.nan, rms_reported=float(np.median([q[1] for q in g])) if g else np.nan)
            out.append(r), d.append(r)
        q = [r for r in d if r["n_reported"] and np.isfinite(r["vis_mag"])]
        if len(q) >= 3:
            a = np.array([r["mag_reported"] for r in q])
            b = np.array([r["vis_mag"] for r in q])
            e = np.array([1.086 * r["sigma_uJy"] / r["flux_uJy"] for r in q])
            obj.append(dict(target=n, batch=info[n]["batch"], n=len(q), range_reported=float(np.ptp(a)), range_this=float(np.ptp(b)), sd_reported=float(a.std(ddof=1)), sd_this=float(b.std(ddof=1)), err=float(np.sqrt((e**2).mean())), diff=float(np.mean(a - b)), da=a - a.mean(), db=b - b.mean(), e=e, rr=np.array([r["rms_reported"] for r in q])))
    S = {}
    for f in "AB":
        L = [o for o in obj if o["batch"] == f]
        if len(L) < 5:
            continue
        da, db = np.concatenate([o["da"] for o in L]), np.concatenate([o["db"] for o in L])
        dd = np.array([o["diff"] for o in L])
        S[f] = dict(objects=len(L), visits=len(da), median_offset_reported_minus_vis=float(np.median(dd)), sd_offset=float(1.4826 * np.median(np.abs(dd - np.median(dd)))), corr_within_object=[float(x) for x in pearsonr(da, db)], spearman=[float(x) for x in spearmanr(da, db)],
                    rms_within_reported=float(np.sqrt(np.concatenate([o["da"]**2 for o in L]).sum() / sum(o["n"] - 1 for o in L))), rms_within_this=float(np.sqrt(np.concatenate([o["db"]**2 for o in L]).sum() / sum(o["n"] - 1 for o in L))),
                    median_error_this=float(np.median(np.concatenate([o["e"] for o in L]))), median_error_reported=float(np.nanmedian(np.concatenate([o["rr"] for o in L]))), median_range_reported=float(np.median([o["range_reported"] for o in L])), median_range_this=float(np.median([o["range_this"] for o in L])),
                    n_range_reported_gt1=int(sum(o["range_reported"] > 1 for o in L)), n_range_this_gt1=int(sum(o["range_this"] > 1 for o in L)), corr_range=[float(x) for x in spearmanr([o["range_reported"] for o in L], [o["range_this"] for o in L])])
    json.dump(S, open(root / "results/compare_summary.json", "w"), indent=1)
    with open(root / "results/compare_visits.csv", "w", newline="") as fo:
        w = csv.DictWriter(fo, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: (f"{x:.5g}" if isinstance(x, (float, np.floating)) and np.isfinite(x) else "" if isinstance(x, (float, np.floating)) else x) for k, x in r.items()} for r in out])
    fig, ax = plt.subplots(1, 2, figsize=(10, 4), gridspec_kw=dict(wspace=0.25))
    for f, c in (("A", BLUE), ("B", ORANGE)):
        L = [o for o in obj if o["batch"] == f]
        if L:
            ax[0].plot(np.concatenate([o["db"] for o in L]), np.concatenate([o["da"] for o in L]), "o", ms=3, alpha=0.4, mec="none", color=c, label=f"batch {f} ({sum(o['n'] for o in L):,} visits)")
            ax[1].plot([o["range_this"] for o in L], [o["range_reported"] for o in L], "o", ms=4, alpha=0.5, mec="none", color=c, label=f"batch {f} ({len(L)} objects)")
    for x, t, lim in ((ax[0], "Visit magnitude minus object mean", (-1.2, 1.2)), (ax[1], "Range between visits", (0, 2.5))):
        x.plot(lim, lim, color=INK2, lw=1.2, ls=(0, (5, 3)))
        x.set_xlim(lim), x.set_ylim(lim), x.set_title(t, pad=22), x.set_xlabel("this study (VIS mag)"), x.set_ylabel("originally reported (approx. G mag)")
        x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    fig.savefig(root / "figures/fig6_compare.png")
    print(json.dumps(S, indent=1))


if __name__ == "__main__":
    main()
