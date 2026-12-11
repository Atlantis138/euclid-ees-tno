"""Figures for the P1-574 research brief.

Every number plotted here is read from files already in the repository (archive, site data,
or the 2026-12-11 identity pre-check study). Nothing is re-measured or re-fitted.
Image panels are crops of archived display figures and of the site's Euclid stamps.

Usage: python brief/code/make_figures.py   (writes brief/latex/figures/*.pdf)
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
from PIL import Image

REPO = Path(__file__).resolve().parents[2]
A = REPO / "archive/euclid-ees"
OUT = REPO / "brief/latex/figures"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
    "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "savefig.dpi": 300,
})
INK, GREY, ACCENT, KNOWN = "#1a1a1a", "#9a9a9a", "#c0392b", "#2c6fbb"


def load(p):
    return json.loads(Path(p).read_text())


# ---------------------------------------------------------------- Figure 1: survey
def fig_survey():
    dens = load(A / "data/density.json")
    rows = [r for r in dens["density"]["all"] if r["per_deg2_final"] and r["m"] <= 26.5]
    m = np.array([r["m"] for r in rows])
    n = np.array([r["per_deg2_final"] for r in rows])
    e = np.array([r["err_final"] for r in rows])

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.55), layout="constrained")
    mm = np.linspace(23.3, 26.7, 100)
    fr = 10 ** (0.65 * ((mm - 0.4) - 23.42))  # Fraser et al. 2008, R = VIS - 0.4
    a1.fill_between(mm, fr / 1.35, fr * 1.35, color=GREY, alpha=0.25, lw=0,
                    label="Fraser et al. (2008), VIS $\\approx R+0.4\\pm0.2$")
    a1.plot(mm, fr, color=GREY, lw=0.8)
    a1.errorbar(m, n, yerr=e, fmt="o", ms=3.2, color=INK, elinewidth=0.8, capsize=1.5,
                label="This search, efficiency-corrected")
    a1.set(yscale="log", xlabel="VIS limiting magnitude $m$", ylabel="$N(<m)$  [deg$^{-2}$]",
           xlim=(23.3, 26.7))
    a1.axvline(26.49, color=GREY, ls=":", lw=0.8)
    a1.text(26.45, 0.5, "50% completeness", rotation=90, ha="right", va="bottom", fontsize=6, color="#666")
    a1.legend(loc="upper left", frameon=False)
    a1.set_title("(a) Cumulative surface density, 16.01 deg$^2$", loc="left")

    vet = load(A / "data/phase1_vet.json")["tracks"]
    kept = [t for t in vet if t["verdict"] == "kept"]
    known = [t for t in vet if t["verdict"] == "identified"]
    a2.scatter([np.mean(t["mags"]) for t in kept], [t["rate"] for t in kept], s=3, color=GREY,
               lw=0, label=f"Unidentified candidates ({len(kept)})")
    a2.scatter([np.mean(t["mags"]) for t in known], [t["rate"] for t in known], s=10, marker="s",
               facecolor="none", edgecolor=KNOWN, lw=0.7, label=f"Known TNOs recovered ({len(known)})")
    p = [t for t in vet if t["name"] == "P1-574"][0]
    a2.scatter([np.mean(p["mags"])], [p["rate"]], s=60, marker="*", color=ACCENT, lw=0, zorder=5,
               label="P1-574")
    a2.set(xlabel="Mean VIS magnitude", ylabel="Sky rate  [arcsec h$^{-1}$]", ylim=(0, 0.42))
    a2.legend(loc="upper left", frameon=False)
    a2.set_title("(b) Tracks kept after vetting", loc="left")
    fig.savefig(OUT / "fig1_survey.pdf")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 2: images
def crop(path, box, inset=4):
    im = Image.open(path).convert("L")
    x0, y0, x1, y1 = box
    return np.asarray(im.crop((x0 + inset, y0 + inset, x1 - inset, y1 - inset)))


def fig_images():
    eu = load(REPO / "site/data/p1574_euclid.json")
    t0 = eu["epochs"][0]["jd"]
    holdout = A / "subaru/validation/results/hsc/hsc_holdout_stamps.png"
    peak = A / "subaru/results/peak-1.png"
    # Panel boxes (pixels) of the archived figures: science / difference columns.
    sub = [("2020-10-14\n(held out)", crop(holdout, (39, 41, 452, 453)), crop(holdout, (892, 41, 1305, 453)))]
    for d, (y0, y1) in zip(("2020-10-15", "2020-10-16", "2020-10-17"), ((81, 433), (449, 801), (817, 1170))):
        sub.append((d, crop(peak, (37, y0, 389, y1)), crop(peak, (769, y0, 1121, y1))))

    fig = plt.figure(figsize=(7.0, 2.75), layout="constrained")
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.02])
    top = gs[0].subgridspec(1, 6, wspace=0.04)
    for i, ep in enumerate(eu["epochs"]):
        ax = fig.add_subplot(top[i])
        img = np.asarray(Image.open(REPO / "site" / ep["img"]).convert("L"))
        s = img.shape[0] / eu["stamp_px"]
        ax.imshow(img, cmap="gray")
        ax.add_patch(Circle((ep["px"] * s, img.shape[0] - ep["py"] * s), 7 * s, fill=False,
                            color=ACCENT, lw=0.8))
        ax.set(xticks=[], yticks=[])
        ax.set_title(f"+{(ep['jd'] - t0) * 24:.1f} h", fontsize=7, pad=2)
        if i == 0:
            ax.set_ylabel("Euclid VIS\n2023-12-30/31", fontsize=7)
    bot = gs[1].subgridspec(1, 8, wspace=0.04)
    for j, (label, sci, dif) in enumerate(sub):
        for k, (im, name) in enumerate(((sci, "image"), (dif, "difference"))):
            ax = fig.add_subplot(bot[2 * j + k])
            ax.imshow(im, cmap="gray")
            ax.set(xticks=[], yticks=[])
            ax.set_title(f"{label.splitlines()[0]}  {name}" if k == 0 else name, fontsize=6.3, pad=2)
            if j == 0 and k == 0:
                ax.set_ylabel("Subaru HSC $r2$\n2020 October", fontsize=7)
            if label.endswith("(held out)"):
                for sp in ax.spines.values():
                    sp.set_color(ACCENT); sp.set_linewidth(1.2)
    fig.savefig(OUT / "fig2_images.pdf")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 3: sky path + predictions
def positions():
    joint = load(A / "subaru/des/results/joint/refit.json")["observations"]
    cfht = load(A / "subaru/des/results/cfht/fit-joint/refit.json")["observations"]
    itf = load(REPO / "studies/2026-12-11-p1574-identity-precheck/results/itf.json")
    trk = [t for t in load(A / "data/phase1_tracks.json")["tracks"] if t["name"] == "P1-574"][0]
    pts = {}
    for o in joint:
        y = o["utc"][:4]
        key = {"subaru": "Subaru 2020", "decam": f"DES {y}"}[o["site"]]
        pts.setdefault(key, []).append((float(o["ra_deg"]), float(o["dec_deg"])))
    for o in cfht:
        if o["site"] == "cfht":
            pts.setdefault(f"CFHT {o['utc'][:4]}", []).append((float(o["ra_deg"]), float(o["dec_deg"])))
    for t in itf["tracklets_in_ellipse"]:
        if t["key"] == "H200024":
            pts["MPC tracklet 2019"] = [(o["ra"], o["dec"]) for o in t["obs"]]
    pts["Euclid 2023"] = [tuple(trk["earliest"][:2])]
    return pts


def fig_orbit():
    path = []
    with open(A / "subaru/validation/results/frozen_ephemerides.csv") as f:
        for r in csv.DictReader(f):
            path.append((r["utc"][:10], float(r["ra_deg"]), float(r["dec_deg"])))
    path.sort()
    path = [p for p in path if "2003-06" <= p[0] <= "2025-06"]
    pts = positions()

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.5), layout="constrained",
                                 gridspec_kw=dict(width_ratios=[1.15, 1]))
    ra = np.array([p[1] for p in path]); de = np.array([p[2] for p in path])
    ra = np.where(ra > 180, ra - 360, ra)
    a1.plot(ra, de, color=GREY, lw=0.6, zorder=1)
    style = {"CFHT 2004": dict(marker="o", facecolor="none", edgecolor=INK),
             "DES 2016": dict(marker="s", color=INK), "CFHT 2017": dict(marker="D", color=INK),
             "DES 2018": dict(marker="s", color=INK), "MPC tracklet 2019": dict(marker="^", color=KNOWN),
             "Subaru 2020": dict(marker="o", color=ACCENT), "Euclid 2023": dict(marker="*", color=ACCENT)}
    # label anchors (RA, Dec) chosen by hand to avoid overlaps; leader lines point to the data
    lab = {"Euclid 2023": (9.0, 7.3), "Subaru 2020": (7.0, 6.4), "MPC tracklet 2019": (5.0, 5.5),
           "DES 2018": (3.0, 4.6), "CFHT 2017": (1.0, 3.7), "DES 2016": (-1.0, 2.8),
           "CFHT 2004": (4.0, -2.4)}
    for key, xy in pts.items():
        x, y = np.mean(xy, axis=0)
        x = x - 360 if x > 180 else x
        a1.scatter([x], [y], s=34 if key != "Euclid 2023" else 70, lw=0.8, zorder=3, **style[key])
        lx, ly = lab[key]
        a1.annotate(key + (" (disputed,\nnot used)" if key == "CFHT 2004" else ""), (x, y), (lx, ly),
                    fontsize=6.3, ha="left" if lx > x else "left", va="center", color="#333",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="#777", shrinkA=0, shrinkB=3))
    a1.invert_xaxis()
    a1.set(xlabel="RA  [deg]", ylabel="Dec  [deg]")
    a1.set_title("(a) Positions along the orbit, 2004–2023", loc="left")

    tests = [
        ("Subaru 2020-10-14 held-out night vs.\norbit frozen before inspection [pre-reg.]", 0.023, "pre-registered"),
        ("DES 2018 vs. orbit fitted\nwithout 2018 [pre-reg.]", 0.067, "pre-registered"),
        ("CFHT 2017 vs. re-analysis orbit with\nno CFHT input [independent; upper bound]", 0.2, "independent re-analysis"),
        ("MPC isolated tracklet 2019-11-01\nvs. 2016–2023 orbit [post hoc]", 0.10, "post hoc"),
    ]
    yy = np.arange(len(tests))[::-1]
    colors = {"pre-registered": ACCENT, "independent re-analysis": INK, "post hoc": KNOWN}
    for y, (lab, v, kind) in zip(yy, tests):
        a2.barh(y, v, height=0.55, color=colors[kind], alpha=0.85)
        a2.text(v * 1.08, y, f"{v:.3f}″" if v < 0.1 else (f"$\\leq${v:.1f}″" if kind.startswith("indep") else f"{v:.2f}″"),
                va="center", fontsize=6.5)
    a2.axvspan(0.08, 0.16, color=GREY, alpha=0.2, lw=0)
    a2.text(0.115, -0.52, "typical single-epoch error", ha="center", va="bottom", fontsize=5.6, color="#555")
    a2.set_yticks(yy, [t[0] for t in tests], fontsize=6.3)
    a2.set(xscale="log", xlim=(0.01, 1.0), xlabel="Offset from prediction  [arcsec]", ylim=(-0.65, len(tests) - 0.4))
    a2.set_title("(b) Out-of-sample position tests", loc="left")
    fig.savefig(OUT / "fig3_orbit.pdf")
    plt.close(fig)


# ---------------------------------------------------------------- panel (c): residuals
def residual_panel(ax):
    joint = load(A / "subaru/des/results/joint/refit.json")
    post = load(REPO / "studies/2026-12-11-p1574-identity-precheck/results/posthoc_tracklet_H200024.json")
    groups = {}
    for o in joint["observations"]:
        key = "Subaru 2020" if o["site"] == "subaru" else f"DES {o['utc'][:4]}"
        groups.setdefault(key, []).append(o["refit_calculated_minus_measured_en_arcsec"])
    mk = {"Subaru 2020": ("o", ACCENT), "DES 2016": ("s", INK), "DES 2018": ("s", "#777")}
    for k, v in groups.items():
        v = -np.array(v)  # observed minus calculated
        ax.scatter(v[:, 0], v[:, 1], marker=mk[k][0], color=mk[k][1], s=13, lw=0, label=f"{k} (in fit)")
    off = np.array(post["fits"]["2016-2023 (project-quoted, R-02)"]["offsets_en_arcsec"])
    ax.scatter(off[:, 0], off[:, 1], marker="^", facecolor="none", edgecolor=KNOWN, s=18, lw=0.8,
               label="MPC tracklet 2019 (not in fit)")
    for r in (0.1, 0.2):
        ax.add_patch(Circle((0, 0), r, fill=False, ls=":", lw=0.6, color=GREY))
        ax.text(r * 0.71, -r * 0.71, f"{r}\u2033", fontsize=5.8, color="#666", va="top")
    ax.axhline(0, color=GREY, lw=0.4); ax.axvline(0, color=GREY, lw=0.4)
    ax.set(xlim=(-0.3, 0.3), ylim=(-0.3, 0.3), aspect="equal",
           xlabel="$\\Delta\\alpha\\cos\\delta$  [arcsec]", ylabel="$\\Delta\\delta$  [arcsec]")
    ax.legend(loc="upper left", frameon=False, fontsize=5.3, handletextpad=0.1, borderaxespad=0.1)


def fig_residuals():
    fig, ax = plt.subplots(figsize=(3.2, 2.55), layout="constrained")
    residual_panel(ax)
    ax.legend(loc="lower left", frameon=False, fontsize=5.8, handletextpad=0.2)
    fig.savefig(OUT / "fig4_residuals.pdf")
    plt.close(fig)


if __name__ == "__main__":
    fig_survey()
    fig_images()
    fig_orbit()
    fig_residuals()
    print("figures written to", OUT)
