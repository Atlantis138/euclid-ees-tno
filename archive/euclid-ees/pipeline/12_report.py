"""S11: collect the phase-0 numbers into data/phase0.json and draw the diagnostic figures.

Reads only euclid-ees/data/*.json (no network). Writes
  data/phase0.json                  every number quoted in PHASE0_REPORT.md
  figures/fig1_depth_astrometry.png injection completeness; astrometric scatter per stack
  figures/fig2_linking.png          fake-mover linking efficiency; distance recovery
  figures/fig3_candidates.png       tracks: rate vs VIS magnitude
  figures/candidates.md             table of tracks for the report
"""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from common import DATA, load, log, save  # noqa: E402

FIG = os.path.join(os.path.dirname(DATA), "figures")
os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE, GREY, INK, INK2 = "#257de0", "#f47230", "#9a9a9a", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "lines.linewidth": 2})


def binfrac(x, ok, edges):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (x >= lo) & (x < hi)
        n = int(s.sum())
        f = float(ok[s].mean()) if n else None
        e = float(np.sqrt(f * (1 - f) / n)) if n else None
        out.append(dict(lo=round(float(lo), 3), hi=round(float(hi), 3), n=n, frac=None if f is None else round(f, 3),
                        err=None if e is None else round(e, 3)))
    return out


def main():
    sub = load("subset.json")
    obs = sub["obs"]
    ext = {o: load(f"extract_{o}.json") for o in obs}
    ast = load("astrometry.json")["obs"]
    tim = load("timing.json")["rows"]
    rec = load("recover.json")["objects"]
    inj = load("inject_66306.json")
    mot = load("motion.json")
    fake = load("motion_fake.json")
    nulls = {s: load(f"motion_null_{s}.json") for s in (150, 300, 450, 600)}
    nisp = load("nisp.json")
    vet = {t["n"]: t for t in load("vet.json")["tracks"]}

    # ---------------- astrometry & depth
    astro = {o: dict(rms_fit_mas=ast[o]["rms_fit_mas"], median_offset_mas=ast[o]["median_offset_mas"],
                     n_used=ast[o]["n_used"]) for o in obs}
    worst_off = max(max(abs(v) for v in a["median_offset_mas"]) for a in astro.values())
    depth = {o: dict(mag_snr5=round(ext[o]["mag_at_snr5"], 2), mag_snr10=round(ext[o]["mag_at_snr10"], 2),
                     n_snr5=ext[o]["n_snr5"], extract_s=ext[o]["seconds"]) for o in obs}

    # ---------------- known-object recovery
    rows = []
    for r in rec:
        n_cov = r["n_obs"]
        rows.append(dict(name=r["name"], V=r["V"], n_cov=n_cov, n_found=r["n_found"], offset=r.get("offset_arcsec"),
                         unc3=r["unc3"]))
    v24 = [r for r in rows if r["V"] < 24]
    frac24 = sum(r["n_found"] for r in v24) / max(1, sum(r["n_cov"] for r in v24))

    # ---------------- motion search
    t_all = mot["tier1"] + mot["tier2"]
    known_tr = [t for t in t_all if t.get("ident")]
    unid = [t for t in t_all if not t.get("ident")]
    area3 = mot["area_deg2_by_depth"]["3"]
    n_null = {s: len(v["tier1"]) + len(v["tier2"]) for s, v in nulls.items()}
    n_null_slow = {s: sum(1 for t in v["tier1"] + v["tier2"] if t["rate"] <= 1.0) for s, v in nulls.items()}
    tot_null = sum(n_null_slow.values())
    ul95 = (3.0 if tot_null == 0 else tot_null + 2 * np.sqrt(tot_null)) / (len(nulls) * area3)

    F = [f for f in fake["fakes"] if len(f["dets"]) >= 3]
    fm = np.array([f["mag"] for f in F])
    fr = np.array([f["rate"] for f in F])
    fok = np.array([f["found_tier"] is not None for f in F])
    eff_mag = binfrac(fm, fok, np.array([23, 24, 25, 25.5, 26, 26.5]))
    eff_rate = binfrac(fr, fok, np.array([0.02, 0.035, 0.05, 0.1, 0.3, 1.0]))
    dd = [(f["dist_au"], f["fit_dist"], len(f["dets"])) for f in F if f.get("fit_dist")]
    cover = sum(1 for t, d, n in dd if (d["lo"] is None or t >= d["lo"]) and (d["hi"] is None or t <= d["hi"]))
    strong = [(t, d["au"]) for t, d, n in dd if d["k_sig"] > 3 and d["au"]]
    dist_stats = dict(n_found=len(dd), interval_contains_truth=cover,
                      n_k_gt_3sigma=len(strong),
                      median_abs_frac_err_k_gt_3sigma=round(float(np.median([abs(a - t) / t for t, a in strong])), 3)
                      if strong else None)

    tracks = []
    for i, t in enumerate(t_all):
        name = (t.get("ident") or {}).get("name")
        key = name if name else f"cand{i}"
        nis = nisp["targets"].get(key, {})
        col = {}
        # guard against contamination (a star or artefact in one NISP stamp): for objects with a clear
        # detection, drop per-stack values more than 1 mag from the object's median over all bands/stacks
        allm = [v["combined"][b]["mag"] for v in nis.values() if isinstance(v, dict)
                for b in v.get("combined", {}) if (v["combined"][b].get("snr") or 0) > 3
                and v["combined"][b].get("mag") is not None]
        med = float(np.median(allm)) if len(allm) >= 3 else None
        for b in ("Y", "J", "H"):
            vals = [v["combined"][b] for v in nis.values() if isinstance(v, dict) and b in v.get("combined", {})]
            vals = [v for v in vals if v.get("snr") is not None and v["n"] > 0 and v.get("mag") is not None]
            if med is not None:
                vals = [v for v in vals if abs(v["mag"] - med) < 1.0 or v["snr"] < 3]
            if vals:
                w = np.array([v["snr"] for v in vals])
                fl = np.array([10 ** (-0.4 * v["mag"]) for v in vals])
                ef = fl / np.maximum(np.abs(w), 1e-3)
                wt = 1 / ef ** 2
                fm_ = float(np.sum(fl * wt) / np.sum(wt))
                ef_ = float(1 / np.sqrt(np.sum(wt)))
                col[b] = dict(snr=round(fm_ / ef_, 1), mag=round(-2.5 * np.log10(fm_), 2) if fm_ > 0 else None)
        vt = vet.get(i, {})
        tracks.append(dict(n=i, tier=t["tier"], ident=name, n_det=len(t["dets"]),
                           stacks=[d["obs"] for d in t["dets"]], ra=round(t["ra0"], 5), dec=round(t["dec0"], 5),
                           jd0=t["t0"], rate=t["rate"], pa=t["pa"], vis=round(float(np.median(t["mags"])), 2),
                           chi2=round(t["chi2"], 2), dof=t["dof"], k_sig=t["dist"]["k_sig"], dist_au=t["dist"]["au"],
                           dist_lo=t["dist"]["lo"], dist_hi=t["dist"]["hi"], nisp=col,
                           vet_static_max=max((s["static_sn"] for s in vt.get("stacks", [])[1:]), default=None)))

    res = dict(
        subset=dict(obs=obs, span_h=sub["span_h"], gb=sub["stk_wgt_gb"]),
        timing_offset_s=dict(median=round(float(np.median([r["dt_mid_s"] for r in tim])), 2), n=len(tim)),
        astrometry=dict(per_stack=astro, worst_median_offset_mas=worst_off, criterion_mas=30),
        depth=dict(per_stack=depth, m50_injection_66306=inj["m50"], plateau=inj["plateau"],
                   lost_reasons=inj["lost_reasons"],
                   max_extract_s=max(d["extract_s"] for d in depth.values())),
        known=dict(rows=rows, frac_stacks_found_V_lt_24=round(frac24, 3), criterion=0.7),
        motion=dict(n_tracks=len(t_all), n_known=len(known_tr), n_unidentified=len(unid), area_ge3_deg2=area3,
                    area_by_depth=mot["area_deg2_by_depth"], null_tracks=n_null, null_tracks_rate_le_1=n_null_slow,
                    false_per_deg2_ul95=round(float(ul95), 2), criterion_false_per_deg2=20,
                    fake=dict(eligible=len(F), found=int(fok.sum()), by_mag=eff_mag, by_rate=eff_rate,
                              other_tracks=fake["n_other_tracks"], distance=dist_stats),
                    tracks=tracks),
    )
    save("phase0.json", res)

    # ---------------- figure 1
    comp = inj["completeness"]
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.4))
    m = [c["mag"] for c in comp]
    ax[0].plot(m, [c["frac"] for c in comp], color=BLUE)
    ax[0].axvline(inj["m50"], color=INK2, lw=1, ls="--")
    ax[0].text(inj["m50"] - 0.08, 0.08, f"m50 = {inj['m50']:.2f}", ha="right", color=INK, fontsize=8)
    ax[0].set(xlabel="injected VIS magnitude (AB)", ylabel="fraction recovered (S/N ≥ 5, point-like)",
              ylim=(0, 1.02), title="Point-source completeness, stack 66306")
    ax[0].title.set_fontsize(9)
    xs = np.arange(len(obs))
    ax[1].plot(xs, [astro[o]["rms_fit_mas"][0] for o in obs], "o", ms=6, color=BLUE, label="RA·cosδ")
    ax[1].plot(xs, [astro[o]["rms_fit_mas"][1] for o in obs], "s", ms=6, color=ORANGE, label="Dec")
    ax[1].axhline(30, color=INK2, lw=1, ls="--")
    ax[1].text(len(obs) - 0.6, 28, "pass line 30 mas", ha="right", va="top", color=INK, fontsize=8)
    ax[1].set_xticks(xs, obs, rotation=45, fontsize=7)
    ax[1].set(ylabel="Gaia DR3 residual scatter (mas)", ylim=(0, 32), title="Stack astrometry vs Gaia DR3")
    ax[1].title.set_fontsize(9)
    ax[1].legend(frameon=False, fontsize=8, loc="center right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_depth_astrometry.png"), dpi=150)

    # ---------------- figure 2
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.4))
    for a, eff, lab, logx in ((ax[0], eff_mag, "VIS magnitude", False), (ax[1], eff_rate, "rate (″/h)", True)):
        xc = [np.sqrt(e["lo"] * e["hi"]) if logx else (e["lo"] + e["hi"]) / 2 for e in eff if e["n"]]
        a.errorbar(xc, [e["frac"] for e in eff if e["n"]], yerr=[e["err"] for e in eff if e["n"]], fmt="o-",
                   color=BLUE, ms=6, capsize=0)
        for x, e in zip(xc, [e for e in eff if e["n"]]):
            a.text(x, 0.03, f"n={e['n']}", ha="center", fontsize=7, color=INK2)
        a.set(xlabel=lab, ylabel="fraction linked", ylim=(0, 1.05))
        if logx:
            a.set_xscale("log")
            a.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5, 1.0], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"])
            a.minorticks_off()
    ax[0].set_title("Linking efficiency (fakes seen in ≥3 stacks)", fontsize=9)
    ax[1].set_title("Linking efficiency vs rate", fontsize=9)
    tt = np.array([t for t, d, n in dd if d["au"]])
    aa = np.array([d["au"] for t, d, n in dd if d["au"]])
    ks = np.array([d["k_sig"] for t, d, n in dd if d["au"]])
    lo3 = ks <= 3
    ax[2].plot(tt[lo3], aa[lo3], "o", ms=4, color=GREY, label="curvature ≤ 3σ")
    ax[2].plot(tt[~lo3], aa[~lo3], "o", ms=6, color=ORANGE, label="curvature > 3σ")
    ax[2].plot([15, 90], [15, 90], color=INK2, lw=1)
    ax[2].set(xscale="log", yscale="log", xlim=(15, 90), ylim=(3, 1000), xlabel="true distance (AU)",
              ylabel="distance from curvature (AU)")
    ax[2].set_xticks([20, 30, 40, 60, 80], ["20", "30", "40", "60", "80"])
    ax[2].set_yticks([3, 10, 30, 100, 300, 1000], ["3", "10", "30", "100", "300", "1000"])
    ax[2].minorticks_off()
    ax[2].set_title("Distance from observer acceleration (fakes)", fontsize=9)
    ax[2].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_linking.png"), dpi=150)

    # ---------------- figure 3
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    kn = [t for t in tracks if t["ident"]]
    un = [t for t in tracks if not t["ident"]]
    ax.plot([t["vis"] for t in un], [t["rate"] for t in un], "o", ms=7, color=ORANGE, mec="white", mew=1.2,
            label=f"unidentified ({len(un)})")
    ax.plot([t["vis"] for t in kn], [t["rate"] for t in kn], "s", ms=8, color=BLUE, mec="white", mew=1.2,
            label=f"known TNO ({len(kn)})")
    for t in kn:
        dy = -10 if t["ident"] == "2013 SE106" else 2
        ax.annotate(t["ident"], (t["vis"], t["rate"]), xytext=(6, dy), textcoords="offset points", fontsize=7,
                    color=INK)
    ax.set(xlabel="VIS magnitude (AB, median over stacks)", ylabel="sky rate (″/h)", ylim=(0, 0.35))
    ax.set_title(f"Phase-0 tracks; null tests: {tot_null} false tracks in {len(nulls)} shifted runs", fontsize=9)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_candidates.png"), dpi=150)

    # ---------------- table
    lines = ["| # | 身份 | 叠加图 | RA | Dec | 速度 ″/h | PA° | VIS | χ²/dof | 弯曲显著性 | 距离 AU (1σ) | NISP Y/J/H S/N |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for t in tracks:
        dist = "—" if t["dist_au"] is None else f"{t['dist_au']:.0f}"
        rng = f"{t['dist_lo'] or 0:.0f}–{t['dist_hi']:.0f}" if t["dist_hi"] else (f">{t['dist_lo']:.0f}" if t["dist_lo"] else "")
        ns = "/".join(f"{t['nisp'][b]['snr']:.0f}" if b in t["nisp"] else "–" for b in ("Y", "J", "H"))
        lines.append(f"| {t['n']} | {t['ident'] or '候选'} | {len(t['stacks'])} | {t['ra']:.4f} | {t['dec']:.4f} | "
                     f"{t['rate']:.3f} | {t['pa']:.0f} | {t['vis']:.2f} | {t['chi2']:.1f}/{t['dof']} | "
                     f"{t['k_sig']:.1f}σ | {dist} ({rng}) | {ns} |")
    open(os.path.join(FIG, "candidates.md"), "w").write("\n".join(lines) + "\n")
    log("phase0.json written;", len(tracks), "tracks;", "false/deg2 UL95", round(float(ul95), 2))


if __name__ == "__main__":
    main()
