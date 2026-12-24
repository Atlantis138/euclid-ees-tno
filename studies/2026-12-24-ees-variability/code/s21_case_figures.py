"""Figures of the directed case study from WORK/case_<target>.pkl."""
import argparse
import pickle
from pathlib import Path

import numpy as np
from matplotlib.patches import Ellipse

from ees_plot import AQUA, BLUE, INK, INK2, ORANGE, err, plt, ref
from s11_case import contrast, ratio_profile
import ees_stats as es
import yaml

root = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--target", default="P1-417")
    ap.add_argument("--out", type=Path, default=root / "figures")
    a = ap.parse_args()
    a.out.mkdir(exist_ok=True)
    D = pickle.load(open(a.work / f"case_{a.target}.pkl", "rb"))
    R, v, m = D["R"], D["visits"], D["main"]
    g = yaml.safe_load(open(root / "config/config.yaml"))["gate"]
    tag = a.target.replace("-", "").lower()
    t0 = m["mid"].min()
    h = lambda t: (np.asarray(t) - t0) * 24
    acc = np.zeros(len(m["mid"]), bool)
    acc[v["ok"]] = True
    pr, C = R["primary"], None
    f, C, _ = contrast(v, R["ref"], R["late"])
    # A: flux series, contrast distribution, ratio likelihood
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.7), gridspec_kw=dict(width_ratios=[1.6, 1.1, 1], wspace=0.28))
    x = ax[0]
    x.errorbar(h(m["mid"][acc]), m["flux"][acc], m["var"][acc]**.5, fmt="o", ms=3.5, color="#9dc8f7", elinewidth=0.9, label="single exposures")
    q = ~acc & np.isfinite(m["flux"])
    if q.any():
        x.errorbar(h(m["mid"][q]), m["flux"][q], m["var"][q]**.5, fmt="x", ms=5, color=INK2, elinewidth=0.7, label="rejected by a quality rule")
    err(x, h(v["t"]), v["f"], np.diag(v["C"])**.5, BLUE, "visit", ms=8, lw=1.8)
    Fe = R["injections"]["const_early"]["flux"]
    ref(x, Fe, f"mean of visits up to {R['ref']}: {Fe:.3f}")
    ref(x, 0.2 * Fe, f"one fifth: {0.2*Fe:.3f}")
    x.axhline(0, color="#9a9a9a", lw=0.8)
    for j, vv in enumerate(v["visit"]):
        x.annotate(vv, (h(v["t"][j]), 0), xycoords=("data", "axes fraction"), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=7, color=INK2)
    x.set_xlabel("hours since first exposure"), x.set_ylabel("flux (µJy)"), x.set_title(f"{a.target}: measured flux on one predicted track", pad=20)
    x.legend(ncol=3, loc="lower left", bbox_to_anchor=(0, 0.99), borderaxespad=0.1)
    x = ax[1]
    b = np.arange(-0.16, 0.0801, 0.006)
    for lab, col, nm in (("const_early", BLUE, "constant source"), ("fade0.5", AQUA, "true ratio 0.5"), ("fade0.2", ORANGE, "true ratio 0.2")):
        d = [contrast(es.visits(r[3], g), R["ref"], R["late"]) for o, m0, rec in D["inj"] for r in rec if r[0] == lab and r[3] is not None]
        d = np.array([c[0][1] - c[0][0] for c in d if c is not None])
        x.hist(d, bins=b, weights=np.full(len(d), 100 / len(d)), histtype="stepfilled", color=col, alpha=0.18)
        x.hist(d, bins=b, weights=np.full(len(d), 100 / len(d)), histtype="step", color=col, lw=2, label=f"{nm} ({len(d):,} injections)")
    ref(x, pr["D"], f"observed {pr['D']:+.3f}", axis="x")
    x.set_xlabel(f"flux {R['late']} − flux {R['ref']} (µJy)"), x.set_ylabel("per cent of injections"), x.set_title("Injected sources, same path", pad=20)
    x.legend(ncol=1, loc="upper left", bbox_to_anchor=(0, 0.93), fontsize=7)
    x.set_ylim(0, x.get_ylim()[1] * 1.35)
    x = ax[2]
    r = np.linspace(-0.5, 1.6, 800)
    x.plot(r, ratio_profile(f, C * R["ratio"]["inflation"]**2, r), color=BLUE)
    ref(x, 3.84, "95 %")
    ref(x, 0.2, "one fifth", axis="x"), ref(x, 1.0, "constant", axis="x")
    x.set_ylim(0, 25), x.set_xlim(-0.5, 1.6)
    x.set_xlabel(f"flux ratio {R['late']} / {R['ref']}"), x.set_ylabel("Δχ²"), x.set_title("Flux ratio likelihood", pad=20)
    fig.savefig(a.out / f"{tag}_flux.png")
    plt.close(fig)
    # B: image panels
    pn = D["panels"]
    n = len(pn)
    fig, ax = plt.subplots(4, n, figsize=(0.95 * n + 0.8, 4.4), gridspec_kw=dict(wspace=0.05, hspace=0.05))
    lim = 5 * np.median([p["real"]["rms"] for p in pn])
    lab = ["data − sky", "static model", "data − model", "constant\ninjection"]
    for k, p in enumerate(pn):
        i = m["keys"].index(p["key"])
        r_ = p["real"]
        res = r_["data"] - np.nan_to_num(r_["model"])
        inj = p["inj"]["data"] - np.nan_to_num(p["inj"]["model"])
        for j, im in enumerate((r_["data"], r_["model"], res, inj)):
            x = ax[j, k]
            x.imshow(im, cmap="gray_r", vmin=-0.5 * lim, vmax=lim, origin="lower", interpolation="nearest")
            s = p["inj"] if j == 3 else r_
            if s["bad"].any() and j != 1:
                o = np.zeros(s["bad"].shape + (4,))
                o[s["bad"]] = (0.96, 0.45, 0.19, 0.45)
                x.imshow(o, origin="lower", interpolation="nearest")
            c = im.shape[0] // 2
            w, U = np.linalg.eigh(p["cov_px"])
            x.add_patch(plt.Circle((c + s["dx"], c + s["dy"]), 2.5, fill=False, color=BLUE if acc[i] else INK2, lw=1.0))
            if j in (0, 2):
                x.add_patch(Ellipse((c + s["dx"], c + s["dy"]), *(2 * 3 * np.sqrt(w[::-1])), angle=float(np.degrees(np.arctan2(U[1, 1], U[0, 1]))), fill=False, color=ORANGE, lw=1.0))
            x.set_xlim(-0.5, im.shape[0] - 0.5), x.set_ylim(-0.5, im.shape[0] - 0.5)
            x.set_xticks([]), x.set_yticks([]), x.grid(False)
            for sp in x.spines.values():
                sp.set_visible(True), sp.set_color("#d0d0d0")
            if k == 0:
                x.set_ylabel(lab[j], fontsize=7, color=INK2)
        ax[0, k].set_title(p["key"].replace("_", "."), fontsize=7, fontweight="normal", loc="center", pad=2, color=INK)
    fig.savefig(a.out / f"{tag}_images.png")
    plt.close(fig)
    # C: matched-filter maps about the predicted track
    gs = D["map_grid"]
    vis = list(D["maps"])
    fig, ax = plt.subplots(1, len(vis), figsize=(2.6 * len(vis) + 0.6, 2.9), gridspec_kw=dict(wspace=0.08))
    for x, vv in zip(np.atleast_1d(ax), vis):
        z = D["maps"][vv]
        im = x.imshow(z[:, :, 0] / z[:, :, 1], cmap="RdBu", vmin=-8, vmax=8, origin="lower", extent=[gs[0] - .03, gs[-1] + .03, gs[0] - .03, gs[-1] + .03], interpolation="nearest")
        e = [q for q in R["exposures"] if q["key"].startswith(vv)]
        e = e[len(e) // 2]
        for s in (1, 3):
            x.add_patch(Ellipse((0, 0), 2 * s * e["err_major_mas"] / 1e3, 2 * s * e["err_minor_mas"] / 1e3, angle=90 - e["err_pa_deg"], fill=False, color=INK, lw=1.0))
        x.set_title(vv, fontweight="normal", loc="center"), x.grid(False)
        x.set_xlabel("offset east (arcsec)")
        x.set_yticks([-0.5, 0, 0.5]), x.set_xticks([-0.5, 0, 0.5])
    np.atleast_1d(ax)[0].set_ylabel("offset north (arcsec)")
    for x in np.atleast_1d(ax)[1:]:
        x.set_yticklabels([])
    cb = fig.colorbar(im, ax=ax, fraction=0.012, pad=0.01)
    cb.set_label("signal / noise"), cb.outline.set_visible(False)
    fig.savefig(a.out / f"{tag}_maps.png")


if __name__ == "__main__":
    main()
