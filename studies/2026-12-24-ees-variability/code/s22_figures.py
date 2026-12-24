"""Main figures. Observation, injection and assumption are named in every legend or title."""
import argparse
import csv
import json
import pickle
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import chi2, norm

import a01_controls as c1
import ees_stats as es
from ees_geom import rows
from ees_plot import AQUA, BLUE, INK, INK2, ORANGE, RAMP, err, plt, ref

root = Path(__file__).resolve().parents[1]
RES = root / "results"
FIG = root / "figures"
rd = lambda n: list(csv.DictReader(open(RES / n)))


def controls(work, g):
    R = c1.load(work, "hold")
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.6), gridspec_kw=dict(wspace=0.28))
    x = ax[0]
    b = np.arange(-6, 6.01, 0.25)
    for key, col, nm in ((None, BLUE, "empty sky"), (25.6, ORANGE, "injected constant source, VIS 25.6")):
        V, O = c1.collect(R, g, key)
        z = V[:, 1] / V[:, 2]
        h = np.histogram(z, b)[0] / len(z) / 0.25
        x.step(b[:-1], np.where(h > 0, h, np.nan), where="post", color=col, lw=1.8, label=f"{nm} ({len(z):,} visits)")
    t = np.linspace(-6, 6, 300)
    x.plot(t, norm.pdf(t), color=INK2, lw=1.2, ls=(0, (5, 3)), label="unit normal")
    x.set_yscale("log"), x.set_ylim(3e-5, 1), x.set_xlabel("(measured − true flux) / quoted error"), x.set_ylabel("density"), x.set_title("Holdout controls: visit errors", pad=40)
    x.legend(loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    x = ax[1]
    for key, col in zip((None, 24.8, 25.6, 26.2), [INK2] + RAMP[1:]):
        V, O = c1.collect(R, g, key)
        p = np.sort(chi2.sf(O[:, 1], O[:, 2]))
        x.plot(np.arange(1, len(p) + 1) / len(p), p, color=col, lw=1.6, label="empty sky" if key is None else f"constant source, VIS {key}")
    x.plot([1e-4, 1], [1e-4, 1], color=INK, lw=1, ls=(0, (5, 3)), label="exact calibration")
    x.set_xscale("log"), x.set_yscale("log"), x.set_xlim(2e-4, 1), x.set_ylim(2e-5, 1), x.set_xlabel("expected fraction"), x.set_ylabel("p of the constant-flux test"), x.set_title("Holdout controls: false alarms", pad=40)
    x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1, fontsize=7.5)
    x = ax[2]
    f = pickle.load(open(work / "controls/fieldstars.pkl", "rb"))
    M, H, L, U = field_star_widths(f, g)
    x.fill_between([22, 27], 0.9, 1.1, color="#cce3fd", alpha=0.5, lw=0)
    x.errorbar(M, H, yerr=[H - L, U - H], fmt="o", color=BLUE, ms=7, mec="white", elinewidth=1.4)
    x.axhline(1, color=INK2, lw=1.2, ls=(0, (5, 3)))
    x.set_xlim(22.2, 26.4), x.set_ylim(0.7, 1.45), x.set_xlabel("VIS magnitude"), x.set_ylabel("68 % half-width of visit pulls"), x.set_title("Real field stars, same pipeline", pad=40)
    x.annotate("shaded: accepted range 0.9–1.1", (0.02, 0.03), xycoords="axes fraction", fontsize=7.5, color=INK2)
    fig.savefig(FIG / "fig1_controls.png")
    plt.close(fig)


def field_star_widths(f, g):
    recs = f["recs"] if isinstance(f, dict) and "recs" in f else f
    mu, z = [], []
    for r in recs:
        m = r["m"] if "m" in r else r
        v = es.visits(m, {**g, "ntemp_min": 0})
        if len(v["f"]) < 2:
            continue
        Ci = np.linalg.inv(v["C"])
        Q, a, s, d = es.constant_fit(v)
        if a <= 0:
            continue
        var = np.diag(v["C"]) - s**2
        mu.append(23.9 - 2.5 * np.log10(a)), z.append((v["f"] - a) / np.sqrt(var))
    mu = np.array(mu)
    e = [22.3, 23.5, 24.0, 24.5, 25.0, 25.5, 26.2]
    M, H, L, U = [], [], [], []
    rng = np.random.default_rng(1)
    w = lambda q: np.subtract(*np.percentile(q, [84.135, 15.865])) / 2
    for a, b in zip(e[:-1], e[1:]):
        k = [z[i] for i in np.where((mu >= a) & (mu < b))[0]]
        if len(k) < 10:
            continue
        bs = [w(np.concatenate([k[i] for i in rng.integers(0, len(k), len(k))])) for _ in range(400)]
        M.append(np.median(mu[(mu >= a) & (mu < b)])), H.append(w(np.concatenate(k))), L.append(np.percentile(bs, 2.5)), U.append(np.percentile(bs, 97.5))
    return map(np.array, (M, H, L, U))


def population():
    P = json.load(open(RES / "population.json"))
    lag = rd("lag_summary.csv")
    sf = rd("structure_function.csv")
    fig, ax = plt.subplots(1, 3, figsize=(14.5, 3.9), gridspec_kw=dict(wspace=0.0, width_ratios=[1.15, 1.0, 0.9]))
    b = ax[1].get_position(); ax[1].set_position([0.52, b.y0, 0.185, b.height])
    b = ax[2].get_position(); ax[2].set_position([0.775, b.y0, 0.19, b.height])
    b = ax[0].get_position(); ax[0].set_position([0.055, b.y0, 0.265, b.height])
    x = ax[0]
    for f, col, dx, nm in (("A", BLUE, -0.09, "batch A"), ("B", ORANGE, 0.09, "batch B")):
        L = [r for r in lag if r["family"] == f and r.get("D")]
        k = [es.WINDOWS.index((int(float(r["lo_h"])), int(float(r["hi_h"])))) for r in L]
        D = np.array([float(r["D"]) for r in L])
        c = np.array([json.loads(r["D_ci95"]) for r in L])
        x.errorbar(np.array(k) + dx, D, yerr=[D - c[:, 0], c[:, 1] - D], fmt="o", color=col, ms=7, mec="white", elinewidth=1.6, label=f"{nm}, observed − constant injections")
        for q, r, d in zip(k, L, c):
            x.annotate(r["n"], (q + dx, d[1]), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=6.5, color=INK2)
    x.axhline(0, color="#9a9a9a", lw=1)
    x.set_xticks(range(6), [f"{a}–{b}" for a, b in es.WINDOWS]), x.set_xlabel("time between visits (h)"), x.set_ylabel("excess of mean[min(z², 16)]"), x.set_title("Variation beyond the errors", pad=34)
    x.legend(loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    x = ax[1]
    names = [("primary_A", "primary: batch A, 3–5 h"), ("A_no_cap", "no cap on z²"), ("A_drop_top1pct", "without the top 1 % of objects"), ("A_kept_only", "originally kept objects"), ("A_recovered_only", "originally removed, restored"), ("A_multi_exposure", "visits with ≥ 2 exposures"), ("B", "batch B")]
    if (RES / "recentre.json").exists():
        Q = json.load(open(RES / "recentre.json"))
        P["A_recentred"] = Q["D_A_recentred"]
        names.insert(6, ("A_recentred", "recentred in the image*"))
    names = [q for q in names if "D" in P[q[0]]]
    for i, (k, nm) in enumerate(names):
        r = P[k]
        x.errorbar(r["D"], -i, xerr=[[r["D"] - r["D_ci95"][0]], [r["D_ci95"][1] - r["D"]]], fmt="o", color=ORANGE if k == "B" else BLUE, ms=7, mec="white", elinewidth=1.6)
    x.set_yticks([-i for i in range(len(names))], [f"{nm} ({P[k]['n']})" for k, nm in names]), x.axvline(0, color="#9a9a9a", lw=1), x.set_xlabel("excess of mean[min(z², 16)]"), x.set_title("Sensitivity set (objects)", pad=34)
    x = ax[2]
    cl = ["<25", "25-25.5", "25.5-26", ">26"]
    for f, col, dx, nm in (("A", BLUE, -0.09, "batch A"), ("B", ORANGE, 0.09, "batch B")):
        L = {r["mag_class"]: r for r in sf if r["family"] == f and r["lo_h"] == "3" and r["hi_h"] == "5"}
        k = [i for i, q in enumerate(cl) if q in L]
        D = np.array([float(L[cl[i]]["rms_rel"]) for i in k]) * 100
        lo, hi = [np.array([float(L[cl[i]][q]) for i in k]) * 100 for q in ("rms_rel_lo95", "rms_rel_hi95")]
        x.errorbar(np.array(k) + dx, D, yerr=[D - lo, hi - D], fmt="o", color=col, ms=7, mec="white", elinewidth=1.6, label=nm)
    x.set_xticks(range(4), cl), x.set_xlabel("VIS magnitude"), x.set_ylabel("rms intrinsic fluctuation (%)"), x.set_ylim(0, None), x.set_title("Size of the variation, 3–5 h", pad=34)
    x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    fig.savefig(FIG / "fig2_population.png")
    plt.close(fig)


def individual():
    T = pickle.load(open(RES / "tests.pkl", "rb"))
    info = {r["target"]: r for r in rows("targets.csv")}
    rb = {r["target"]: r for r in rd("robustness.csv")}
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4), gridspec_kw=dict(wspace=0.2))
    x = ax[0]
    for role, col, nm in (("PRIMARY", BLUE, "batch A"), ("EXTENSION", ORANGE, "batch B")):
        p = np.sort([r["p"] for n, r in T["R"].items() if r["status"] == "tested" and info[n]["role"] == role])
        e = np.arange(1, len(p) + 1) / len(p)
        x.plot(e, p, "o", color=col, ms=4.5, mec="white", mew=0.5, label=f"{nm}, observed ({len(p)} objects)")
    x.plot([1e-3, 1], [1e-3, 1], color=INK2, lw=1.2, ls=(0, (5, 3)), label="constant flux")
    x.set_xscale("log"), x.set_yscale("log"), x.set_xlabel("rank / number of objects"), x.set_ylabel("p of the constant-flux test"), x.set_title("Every tested object", pad=34)
    x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    x = ax[1]
    for role, col, nm in (("PRIMARY", BLUE, "batch A"), ("EXTENSION", ORANGE, "batch B")):
        L = [n for n, r in T["R"].items() if r["status"] == "tested" and info[n]["role"] == role and r["mu"] > 0]
        m = 23.9 - 2.5 * np.log10([T["R"][n]["mu"] for n in L])
        q = np.array([T["R"][n].get("p_bh", 1) <= 0.05 for n in L])
        d = np.array([float(rb[n]["dm_med"]) if rb.get(n, {}).get("dm_med") else np.nan for n in L])
        x.plot(m[~q], d[~q], "o", color=col, ms=4, alpha=0.35, mec="none", label=f"{nm}, constant flux not rejected")
        if q.any():
            lo = np.array([float(rb[n]["dm_lo95"]) for n in np.array(L)[q]])
            hi = np.array([float(rb[n]["dm_hi95"]) for n in np.array(L)[q]])
            x.errorbar(m[q], d[q], yerr=[d[q] - lo, hi - d[q]], fmt="o", color=col, ms=7, mec="white", elinewidth=1.2, label=f"{nm}, corrected p < 0.05")
    x.set_xlabel("mean VIS magnitude"), x.set_ylabel("two-level range (mag)"), x.set_ylim(0, 2), x.set_title("Range between bright and faint visits", pad=34)
    x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    fig.savefig(FIG / "fig3_objects.png")
    plt.close(fig)


def completeness():
    C = rd("completeness.csv")
    A = [r for r in C if r["family"] == "A"]
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw=dict(wspace=0.25))
    x = ax[0]
    for k, col, nm in (("sin", BLUE, "sinusoid, 8 h"), ("double", AQUA, "unequal double peak, 8 h"), ("eclipse", ORANGE, "narrow minimum, 8 h"), ("drop", INK2, "single drop")):
        L = sorted([r for r in A if r["mag_class"] == "all" and r["shape"] == k and (k == "drop" or float(r["period_h"]) == 8)], key=lambda r: float(r["range_mag"]))
        x.plot([float(r["range_mag"]) for r in L], [100 * float(r["visit_first"]) for r in L], "o-", color=col, ms=5, mec="white", label=nm)
    x.set_xlabel("injected range (mag)"), x.set_ylabel("recovered at the corrected threshold (%)"), x.set_ylim(0, 100), x.set_title("Shape (injections, batch A)", pad=34), x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    x = ax[1]
    for cl, col in zip(("<25", "25-25.5", "25.5-26", ">26"), RAMP[::-1]):
        L = sorted([r for r in A if r["mag_class"] == cl and r["shape"] == "sin" and float(r["period_h"]) == 8], key=lambda r: float(r["range_mag"]))
        x.plot([float(r["range_mag"]) for r in L], [100 * float(r["visit_first"]) for r in L], "o-", color=col, ms=5, mec="white", label=f"VIS {cl} ({L[0]['n_objects']})")
    x.set_xlabel("injected range (mag)"), x.set_ylim(0, 100), x.set_title("Brightness (sinusoid, 8 h)", pad=34), x.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    x = ax[2]
    for key, col, nm in (("visit_first", BLUE, "merged visits"), ("exposure_first", ORANGE, "single exposures at their own times")):
        L = sorted([r for r in A if r["mag_class"] == "all" and r["shape"] == "sin" and float(r["range_mag"]) == 0.6], key=lambda r: float(r["period_h"]))
        x.plot([float(r["period_h"]) for r in L], [100 * float(r[key]) for r in L], "o-", color=col, ms=5, mec="white", label=nm)
    for P in (3.74,):
        ref(x, P, f"{P} h", axis="x")
    x.set_xscale("log"), x.set_xticks([2, 3, 4, 6, 8, 12, 16, 24, 32], ["2", "3", "4", "6", "8", "12", "16", "24", "32"]), x.minorticks_off(), x.set_ylim(0, None), x.set_xlabel("photometric repeat time (h)"), x.set_title("Cadence (sinusoid, 0.6 mag)", pad=34), x.legend(loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1)
    fig.savefig(FIG / "fig4_completeness.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    FIG.mkdir(exist_ok=True)
    g = yaml.safe_load(open(root / "config/config.yaml"))["gate"]
    for k, f in dict(controls=lambda: controls(a.work, g), population=population, individual=individual, completeness=completeness).items():
        if not a.only or k in a.only:
            f()
            print(k)


if __name__ == "__main__":
    main()
