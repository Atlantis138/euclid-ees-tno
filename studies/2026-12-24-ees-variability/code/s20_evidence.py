"""Evidence page of one object: flux series, and every exposure before and after subtraction of the static model."""
import argparse
import csv
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import yaml

import ees_stats as es
from ees_plot import AQUA, BLUE, INK, INK2, ORANGE, err, plt, ref
from ees_tracks import Context, as_function
from s11_case import panels
from s08_controls import slim
from s15_robust import aper_visits, lovo_measure

root = Path(__file__).resolve().parents[1]


def page(ctx, name, conf, out, title="", R=None, F=0.15):
    g = conf["gate"]
    td, trk = ctx.data(name), ctx.track(name)
    from ees_scene import measure
    m = measure(td, as_function(trk), conf["engine"])
    v = es.visits(slim(m), g)
    Q, mu, smu, dof = es.constant_fit(v)
    pn = panels(td, trk, m, conf["engine"], [(1, 0.0, 9.0)], max(mu, 1e-3), half=9)
    R = R or pickle.load(open(ctx.work / "targets" / f"{name}.pkl", "rb"))
    t0 = min(e.mid for e in td.exps)
    h = lambda t: (np.asarray(t) - t0) * 24
    n = len(pn)
    nc = min(max(n, 6), 12)
    nr = int(np.ceil(n / nc))
    H1, H2 = 3.1, 2.25 * nr
    fig = plt.figure(figsize=(1.05 * nc + 0.9, H1 + H2 + 0.75))
    og = fig.add_gridspec(2, 1, height_ratios=[H1, H2], hspace=0.75 / ((H1 + H2) / 2))
    ax = fig.add_subplot(og[0])
    gs = og[1].subgridspec(2 * nr, nc, hspace=0.22, wspace=0.06)
    acc = np.zeros(len(td.exps), bool)
    acc[v["ok"]] = True
    ax.errorbar(h(m["mid"][acc]), m["flux"][acc], m["var"][acc]**.5, fmt="o", ms=3, color="#9dc8f7", elinewidth=0.8, label="single exposures", zorder=2)
    q = ~acc & np.isfinite(m["flux"])
    if q.any():
        ax.plot(h(m["mid"][q]), m["flux"][q], "x", color=INK2, ms=5, label="rejected by a quality rule", zorder=2)
    err(ax, h(v["t"]), v["f"], np.diag(v["C"])**.5, BLUE, "visit, PSF method", ms=7)
    va = aper_visits(R, v, g)
    if va:
        err(ax, h(va["t"]) + 0.12, va["f"], np.diag(va["C"])**.5, ORANGE, "visit, aperture method", ms=5)
    vl = es.visits(lovo_measure(R), g)
    ax.plot(h(vl["t"]) - 0.12, vl["f"], "s", color=AQUA, ms=4, mec="white", mew=0.7, label="visit, track without that visit", zorder=4)
    ref(ax, mu, f"mean {mu:.3f} µJy (VIS {23.9-2.5*np.log10(max(mu,1e-6)):.2f})")
    ax.axhline(0, color="#9a9a9a", lw=0.8)
    ax.set_xlabel("hours since first exposure")
    ax.set_ylabel("flux (µJy)")
    ax.set_title(title or name, pad=22)
    ax.legend(ncol=5, loc="lower left", bbox_to_anchor=(0, 1.0), columnspacing=1.2, handletextpad=0.4, borderaxespad=0.2)
    lim = 5 * np.median([p["real"]["rms"] for p in pn])
    for k, p in enumerate(pn):
        i = [e.key for e in td.exps].index(p["key"])
        for row, im in ((0, p["real"]["data"]), (1, p["real"]["data"] - np.nan_to_num(p["real"]["model"]))):
            a = fig.add_subplot(gs[2 * (k // nc) + row, k % nc])
            a.imshow(im, cmap="gray_r", vmin=-0.5 * lim, vmax=lim, origin="lower", interpolation="nearest")
            b = p["real"]["bad"]
            if b.any():
                o = np.zeros(b.shape + (4,))
                o[b] = (0.96, 0.45, 0.19, 0.45)
                a.imshow(o, origin="lower", interpolation="nearest")
            c = im.shape[0] // 2
            a.add_patch(plt.Circle((c + p["real"]["dx"], c + p["real"]["dy"]), 2.5, fill=False, color=BLUE if acc[i] else INK2, lw=1.0))
            a.set_xticks([]), a.set_yticks([]), a.grid(False)
            for s in a.spines.values():
                s.set_visible(True), s.set_color("#d0d0d0")
            if row == 0:
                a.set_title(p["key"].replace("_", "."), fontsize=6.5, fontweight="normal", loc="center", pad=2, color=INK)
            if k % nc == 0:
                a.set_ylabel(("data − sky", "− static model")[row], fontsize=6.5, color=INK2)
    fig.savefig(out, dpi=110)
    plt.close(fig)


CTX = {}


def init(work, conf):
    CTX.update(ctx=Context(work, root / "results/coverage_geom.csv"), conf=conf)


def job(a):
    n, t, out = a
    page(CTX["ctx"], n, CTX["conf"], out / f"{n}.png", t)
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--targets", nargs="*", help="default: every object below the corrected threshold")
    ap.add_argument("--out", type=Path, default=root / "figures/evidence")
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    a.out.mkdir(parents=True, exist_ok=True)
    rb = {}
    if (root / "results/robustness.csv").exists():
        rb = {r["target"]: r for r in csv.DictReader(open(root / "results/robustness.csv"))}
    J = []
    for n in a.targets or [n for n, r in rb.items() if r["class"] != "not detected"]:
        r = rb.get(n)
        t = n if r is None else f"{n}   p = {float(r['p']):.2g}, corrected p = {float(r['p_bh']):.2g}, {r['class']}" if r["p_bh"] else f"{n}   p = {float(r['p']):.2g}"
        J.append((n, t, a.out))
    with Pool(4, initializer=init, initargs=(a.work, conf)) as p:
        L = p.map(job, J, chunksize=2)
    print(len(L), "pages")


if __name__ == "__main__":
    main()
