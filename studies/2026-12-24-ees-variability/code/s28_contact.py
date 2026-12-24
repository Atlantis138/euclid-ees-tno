"""Contact sheets for the image inspection (R6): co-moving mean of every visit (data - sky - static model) for each selected object."""
import argparse
import csv
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import yaml
from scipy.ndimage import map_coordinates

import ees_stats as es
from ees_plot import INK, INK2, ORANGE, BLUE, plt
from ees_scene import DEF, measure, predict_pixels
from ees_tracks import Context, as_function
from s08_controls import slim
from s11_case import panels

root = Path(__file__).resolve().parents[1]
G = {}


def init(work, conf):
    G["ctx"], G["conf"] = Context(work, root / "results/coverage_geom.csv"), conf


def stamps(n, half=7):
    ctx, conf = G["ctx"], G["conf"]
    td, trk = ctx.data(n), ctx.track(n)
    m = measure(td, as_function(trk), conf["engine"])
    v = es.visits(slim(m), conf["gate"])
    pn = {p["key"]: p for p in panels(td, trk, m, conf["engine"], [(1, 0.0, 9.0)], 0.1, half=half + 2)}
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1].astype(float)
    out = []
    for vis in v["visit"]:
        S, W = np.zeros(xx.shape), np.zeros(xx.shape)
        for i in v["ok"]:
            if m["visit"][i] != vis:
                continue
            r = pn[m["keys"][i]]["real"]
            im = r["data"] - np.nan_to_num(r["model"])
            g = (~r["bad"] & np.isfinite(im)).astype(float)
            c = half + 2
            # detector orientation is common to all exposures of the survey to within a few degrees
            q = [yy + c + r["dy"], xx + c + r["dx"]]
            w = map_coordinates(g, q, order=1)
            S += map_coordinates(np.where(g > 0, im, 0.0), q, order=1)
            W += w
        out.append(np.where(W > 0.3, S / np.maximum(W, 0.3), np.nan))
    lab = [f"{(t - v['t'].min()) * 24:.1f} h\n{f:.3f}±{s:.3f}" for t, f, s in zip(v["t"], v["f"], np.diag(v["C"])**.5)]
    mch = max(m["chi"][i] for i in v["ok"])
    return n, out, lab, f"chi {mch:.1f}  static {max(abs(m['stat'][i]) for i in v['ok']):.3f}", float(np.median([p["real"]["rms"] for p in pn.values()]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--targets", nargs="*")
    ap.add_argument("--per", type=int, default=18)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    rb = {r["target"]: r for r in csv.DictReader(open(root / "results/robustness.csv"))}
    L = a.targets or [n for n, r in sorted(rb.items(), key=lambda q: float(q[1]["p"])) if r["class"] != "not detected"]
    with Pool(4, initializer=init, initargs=(a.work, conf)) as p:
        Z = p.map(stamps, L, chunksize=2)
    nc = max(len(z[1]) for z in Z)
    nc = min(nc, 11)
    for s in range(0, len(Z), a.per):
        B = Z[s:s + a.per]
        half = (len(B) + 1) // 2
        fig, ax = plt.subplots(half, 2 * nc + 1, figsize=(0.62 * (2 * nc + 1) + 1.2, 0.98 * half), gridspec_kw=dict(wspace=0.05, hspace=0.62), squeeze=False)
        for x in ax.ravel():
            x.axis("off")
        for k, (n, im, lab, t, rms) in enumerate(B):
            r, c0 = k % half, (k // half) * (nc + 1)
            for j in range(min(len(im), nc)):
                x = ax[r, c0 + j]
                x.imshow(im[j], cmap="gray_r", vmin=-1.2 * rms, vmax=3.5 * rms, origin="lower", interpolation="nearest")
                x.add_patch(plt.Circle((7, 7), 2.5, fill=False, color=BLUE, lw=0.6))
                x.text(0.5, -0.05, lab[j], transform=x.transAxes, ha="center", va="top", fontsize=4.2, color=INK2)
            q = rb.get(n, {})
            ax[r, c0].text(0, 1.06, f"{n}  p {float(q.get('p', 1)):.1g}  R {''.join(q.get(f'R{i}_pass') or '-' for i in range(1, 6))}  {t}", transform=ax[r, c0].transAxes, fontsize=5, color=INK, fontweight="bold")
        fig.savefig(a.out / f"sheet_{s//a.per+1:02d}.png", dpi=170)
        plt.close(fig)
    print(len(Z), "objects")


if __name__ == "__main__":
    main()
