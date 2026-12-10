"""Phase 1, P8: collect every number quoted in PHASE1_REPORT.md into data/phase1.json and draw the figures.

Reads only euclid-ees/data/*.json (no network). Writes
  data/phase1.json                      all numbers of the report
  figures/p1_fig1_sky.png               footprints, tile edges, tracks by status
  figures/p1_fig2_efficiency.png        fake linking efficiency vs magnitude and rate; injection depth per obs
  figures/p1_fig3_tracks.png            rate vs VIS magnitude of all tracks by status
  figures/p1_fig4_density.png           efficiency-corrected N(<m)
  figures/p1_candidates.md              table of kept candidates
"""
import glob
import importlib
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from common import DATA, load, log, save  # noqa: E402

FIG = os.path.join(os.path.dirname(DATA), "figures")
os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE, GREEN, GREY, INK, INK2 = "#257de0", "#f47230", "#2a9d5b", "#9a9a9a", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "lines.linewidth": 2})


def rate_ticks(axis, ticks=(0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5)):
    """Plain-number ticks on a log axis (the default 3x10^-2 labels collide)."""
    from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator, FormatStrFormatter
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FormatStrFormatter("%g"))
    axis.set_minor_locator(NullLocator())
    axis.set_minor_formatter(NullFormatter())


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


def opt(name):
    p = os.path.join(DATA, name)
    return load(name) if os.path.exists(p) else None


def main():
    inv = load("inventory.json")["obs"]
    status = load("survey_status.json")
    P = load("phase1_tracks.json")
    vet = {r["name"]: r for r in load("phase1_vet.json")["tracks"]}
    tiles = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(DATA, "tiles", "tile_*.json")))]
    rec = opt("recover_all.json")
    single = opt("single_phase1.json")
    nisp = opt("nisp_phase1.json")
    itf = opt("mpc_itf.json")
    dens = opt("density.json")

    # ---------------- processing
    done = status["done"]
    per_obs_min = [(v["extract_s"] + v["astrometry_s"]) / 60 for v in done.values()]
    no_stack = sorted(o["id"] for o in inv if not (o["stk"] and o["wgt"]))
    proc = dict(n_obs=len(inv), n_no_stack=len(no_stack), no_stack=no_stack,
                n_processed=len(load("astrometry.json")["obs"]),
                median_min_per_obs=round(float(np.median(per_obs_min)), 1) if per_obs_min else None,
                max_min_per_obs=round(float(np.max(per_obs_min)), 1) if per_obs_min else None)
    ext = {}
    for p in glob.glob(os.path.join(DATA, "extract_*.json")):
        e = json.load(open(p))
        ext[os.path.basename(p)[8:-5]] = e
    m5 = np.array([e["mag_at_snr5"] for e in ext.values() if e.get("mag_at_snr5")])
    proc["mag_at_snr5_median"] = round(float(np.median(m5)), 2) if len(m5) else None
    proc["mag_at_snr5_range"] = [round(float(m5.min()), 2), round(float(m5.max()), 2)] if len(m5) else None
    ast = load("astrometry.json")["obs"]
    rms = np.array([np.hypot(*a["rms_fit_mas"]) / np.sqrt(2) for a in ast.values() if a.get("rms_fit_mas")])
    proc["gaia_rms_fit_mas_median"] = round(float(np.median(rms)), 2) if len(rms) else None

    # ---------------- injection depth
    inj = {}
    for p in sorted(glob.glob(os.path.join(DATA, "inject_*.json"))):
        d = json.load(open(p))
        inj[d["obs"]] = dict(m50=d["m50"], plateau=d["plateau"], completeness=d["completeness"])
    m50 = np.array([v["m50"] for v in inj.values()])
    depth = dict(obs=list(inj), m50=[round(float(v), 3) for v in m50],
                 m50_mean=round(float(m50.mean()), 3), m50_std=round(float(m50.std(ddof=1)), 3) if len(m50) > 1 else None)

    # ---------------- search: area, nulls, fakes
    S = P["summary"]
    area3 = S["area_deg2_by_min_stacks"]["3"]
    nulls = P["null"]
    n_null = {k: len(v) for k, v in nulls.items()}
    tot = sum(n_null.values())
    null_rate = tot / (len(nulls) * area3)
    null_ul95 = (3.0 if tot == 0 else tot + 2 * np.sqrt(tot)) / (len(nulls) * area3)
    null_tracks = [x for t in tiles for v in t.get("null", {}).values() for x in v]
    n_null_t1 = sum(1 for x in null_tracks if x["tier"] == 1)
    null_by_tier = dict(tier1=n_null_t1, tier2=len(null_tracks) - n_null_t1,
                        tier1_rate=round(n_null_t1 / (len(nulls) * area3), 4),
                        mags=[x["mags"] for x in null_tracks])
    F = [f for t in tiles for f in t.get("fakes", [])]
    E = [f for f in F if f["n_det"] >= 3]
    fm = np.array([f["mag"] for f in E])
    fr = np.array([f["rate"] for f in E])
    fok = np.array([bool(f["found_tier"]) for f in E])
    fakes = dict(n=len(F), eligible=len(E), found=int(fok.sum()), eff=round(float(fok.mean()), 4),
                 by_mag=binfrac(fm, fok, np.array([23, 24, 25, 25.5, 26, 26.5, 27])),
                 by_rate=binfrac(fr, fok, np.array([0.02, 0.035, 0.05, 0.1, 0.3, 1.0])))
    dd = [(f["dist_au"], f["fit_dist"]) for f in E if f.get("fit_dist")]
    cover = sum(1 for t, d in dd if (d["lo"] is None or t >= d["lo"]) and (d["hi"] is None or t <= d["hi"]))
    fakes["dist_interval_contains_truth"] = [cover, len(dd)]

    # ---------------- tracks and vetting
    tr = P["tracks"]
    verdicts = {}
    for t in tr:
        v = vet[t["name"]]["verdict"]
        verdicts[v] = verdicts.get(v, 0) + 1
    rej_rules = {}
    for r in vet.values():
        if r["verdict"] == "rejected":
            for k in r["reasons"]:
                rej_rules[k] = rej_rules.get(k, 0) + 1
    kept = [t for t in tr if vet[t["name"]]["verdict"] == "kept"]
    for t in kept:
        mg = np.array(t["mags"])
        me = np.array([d["magerr"] for d in t["dets"]])
        t["_mag_consistent"] = bool(np.ptp(mg) <= 0.5 + 3 * np.sqrt(np.max(me) ** 2 * 2))
    lowconf = [t["name"] for t in kept if t["tier"] == 2 and not t["_mag_consistent"]]
    # rule 1 cannot test tracks that move < 0.4" in the whole arc: static sources with jitter look the same
    untestable = [t["name"] for t in kept if vet[t["name"]].get("static_test", "").startswith("untestable")]
    rule3_literal = sum(1 for r in vet.values() if r["verdict"] != "identified" and r.get("rule3_literal"))

    # ---------------- known-object recovery (plan 8: V < 24, unc3 <= 60": >= 70 %)
    known = None
    if rec:
        rows = []
        for r in rec["objects"]:
            proc_st = {o: s for o, s in r["stacks"].items() if s.get("status") != "not processed"}
            rows.append(dict(name=r["name"], V=r["V"], n_cov=len(proc_st), n_found=r["n_found"], unc3=r["unc3"]))
        v24 = [r for r in rows if r["V"] < 24]
        known = dict(rows=rows, frac_v24=round(sum(r["n_found"] for r in v24) / max(1, sum(r["n_cov"] for r in v24)), 3),
                     n_objects=len(rows), n_objects_found=sum(1 for r in rows if r["n_found"] > 0))

    # ---------------- single-exposure astrometry, NISP, ITF, density
    sing = None
    if single:
        fits = {R["name"]: R["fit"] for R in single["tracks"]}
        adopted = (single["summary"].get("k_pull_pval") or 0) >= 0.01      # PHASE1_PLAN 7
        cand = [R for R in single["tracks"] if not R.get("known") and R["fit"].get("status") == "ok"]
        bounded = [R["name"] for R in cand if (R["fit"].get("dist") or {}).get("hi")]
        lower_only = [R["name"] for R in cand if (R["fit"].get("dist") or {}).get("lo")
                      and not (R["fit"].get("dist") or {}).get("hi")]
        sing = dict(summary=single["summary"], error_model=single["error_model"], adopted=adopted,
                    n_candidates=len([R for R in single["tracks"] if not R.get("known")]), n_candidates_fit=len(cand),
                    n_bounded=len(bounded), n_lower_only=len(lower_only),
                    known={R["known"]: dict(track=R["name"], dist=R["fit"].get("dist"), k_pull=R["fit"].get("k_pull"),
                                            delta_au=R.get("horizons_delta_au"), rms_mas=R["fit"].get("rms_mas"))
                           for R in single["tracks"] if R.get("known")},
                    tracks=fits)
    itf_s = None
    if itf:
        itf_s = dict(n_lines=itf["n_lines"], n_tracklets=itf["n_tracklets"], n_in_strip=itf["n_in_strip"],
                     n_tracks_with_match=sum(1 for t in itf["tracks"] if t["matches"]))

    nisp_s = None
    if nisp:
        PG = importlib.import_module("23_page1")
        nisp_s = PG.nisp_summary(nisp, {"tracks": tr}, {k: v["verdict"] for k, v in vet.items()})
    out = dict(processing=proc, depth=depth, search=dict(summary=S, area3=area3, null=n_null, null_rate=round(null_rate, 3),
                                                       null_ul95=round(float(null_ul95), 3)),
               null_by_tier=null_by_tier,
               fakes=fakes, verdicts=verdicts, rejected_by_rule=rej_rules, n_kept=len(kept),
               rule3_literal_would_reject=rule3_literal,
               low_confidence_tier2=lowconf, rule1_untestable=untestable, known=known, single=sing, itf=itf_s, nisp=nisp_s,
               density=dens["density"] if dens else None,
               sanity=dict(null_ok=null_rate <= 1.0,
                           known_ok=None if not known else known["frac_v24"] >= 0.7,
                           time_ok=None if not per_obs_min else max(per_obs_min) <= 20))
    save("phase1.json", out)
    log({k: out[k] for k in ("verdicts", "rejected_by_rule", "n_kept", "sanity")})

    # ---------------- figures
    stat_col = {"identified": BLUE, "kept": ORANGE, "rejected": GREY}
    # fig 1: sky
    fig, ax = plt.subplots(figsize=(10, 3.2))
    for o in inv:
        p = np.array([q for f in o["vis"] for q in f["poly"]])
        ax.plot([p[:, 0].min(), p[:, 0].max(), p[:, 0].max(), p[:, 0].min(), p[:, 0].min()],
                [p[:, 1].min(), p[:, 1].min(), p[:, 1].max(), p[:, 1].max(), p[:, 1].min()],
                color="#d0d0d0" if o["stk"] else "#f2b8b8", lw=0.6, zorder=1)
    for t in tiles:
        ax.axvline(t["ra_a"], color="#ececec", lw=0.8, zorder=0)
    for st, c in stat_col.items():
        pts = [(t["earliest"][0], t["earliest"][1]) for t in tr if vet[t["name"]]["verdict"] == st]
        if pts:
            pts = np.array(pts)
            ax.scatter(pts[:, 0], pts[:, 1], s=10, color=c, label=f"{st} ({len(pts)})", zorder=3,
                       edgecolor="white", linewidth=0.4)
    ax.invert_xaxis()
    ax.set_xlabel("RA (deg)")
    ax.set_ylabel("Dec (deg)")
    ax.set_aspect("equal")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.savefig(os.path.join(FIG, "p1_fig1_sky.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    # fig 2: efficiency
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.1))
    for a, key, xl in ((ax[0], "by_mag", "VIS (AB)"), (ax[1], "by_rate", "rate (\"/h)")):
        b = [x for x in fakes[key] if x["n"]]
        xs = [(x["lo"] + x["hi"]) / 2 for x in b]
        a.errorbar(xs, [x["frac"] for x in b], yerr=[x["err"] for x in b], color=BLUE, marker="o", ms=4, capsize=0)
        a.set_ylim(0, 1.05)
        a.set_xlabel(xl)
        a.set_ylabel("linked fraction (fakes in >= 3 stacks)")
    ax[1].set_xscale("log")
    rate_ticks(ax[1].xaxis)
    for o, v in inj.items():
        c = v["completeness"]
        ax[2].plot([q["mag"] for q in c], [q["frac"] for q in c], lw=1.2, color=ORANGE if o == "66306" else BLUE,
                   alpha=0.9 if o == "66306" else 0.5)
    ax[2].set_xlabel("injected VIS (AB)")
    ax[2].set_ylabel("detected fraction")
    ax[2].set_title(f"{len(inj)} observations: m50 = {depth['m50_mean']:.2f} ± {depth['m50_std'] or 0:.2f}", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "p1_fig2_efficiency.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    # fig 3: rate vs mag
    fig, ax = plt.subplots(figsize=(5.4, 3.6))
    for st, c in stat_col.items():
        sel = [t for t in tr if vet[t["name"]]["verdict"] == st]
        if sel:
            ax.scatter([np.mean(t["mags"]) for t in sel], [t["rate"] for t in sel], s=14, color=c,
                       label=f"{st} ({len(sel)})", edgecolor="white", linewidth=0.4)
    ax.set_yscale("log")
    rate_ticks(ax.yaxis)
    ax.set_xlabel("mean VIS (AB)")
    ax.set_ylabel("rate (\"/h)")
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(os.path.join(FIG, "p1_fig3_tracks.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    # fig 4: density
    if dens:
        D = dens["density"]
        fig, ax = plt.subplots(figsize=(5.4, 3.6))
        cf = D.get("combined_completeness") or 1.0      # D13: vetting and wrel losses the fakes do not contain
        a = [r for r in D["all"] if r["per_deg2"]]
        ax.errorbar([r["m"] for r in a], [r["per_deg2"] / cf for r in a], yerr=[r["err"] / cf for r in a], color=BLUE,
                    marker="o", ms=4, label=f"all ({D['area_deg2_ge3']} deg²)")
        for g, c in zip(D["by_beta"], (ORANGE, GREEN)):
            b = [r for r in g["cum"] if r["per_deg2"]]
            if b:
                ax.errorbar([r["m"] + 0.04 for r in b], [r["per_deg2"] / cf for r in b], yerr=[r["err"] / cf for r in b],
                            color=c,
                            marker="s", ms=3, lw=1.2, label=(f"|β| < {g['beta'][1]:.2f}° ({g['area_deg2']} deg²)" if g["beta"][0] == 0
                                   else f"|β| > {g['beta'][0]:.2f}° ({g['area_deg2']} deg²)"))
        ax.set_yscale("log")
        ax.set_xlabel("VIS limit m")
        ax.set_ylabel("N(<m) per deg² (all corrections)")
        ax.legend(frameon=False, fontsize=8)
        fig.savefig(os.path.join(FIG, "p1_fig4_density.png"), dpi=150, bbox_inches="tight")
        plt.close(fig)
    # fig 5: distances from the single-exposure fits (observer-acceleration parallax)
    if single:
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
        kn = [R for R in single["tracks"] if R.get("known") and (R["fit"].get("dist") or {}).get("hi")]
        h = np.array([R["horizons_delta_au"] for R in kn])
        f = np.array([R["fit"]["dist"]["au"] for R in kn])
        lo = np.array([R["fit"]["dist"]["lo"] for R in kn])
        hi = np.array([R["fit"]["dist"]["hi"] for R in kn])
        ax[0].errorbar(h, f, yerr=[f - lo, hi - f], fmt="o", ms=4, color=BLUE, lw=1.2, capsize=0)
        ax[0].plot([25, 80], [25, 80], color=GREY, lw=1, zorder=0)
        ax[0].set_xlim(25, 80)
        ax[0].set_ylim(15, 120)
        ax[0].set_xlabel("Horizons distance from Euclid (AU)")
        ax[0].set_ylabel("fitted distance, 1σ (AU)")
        ax[0].set_title(f"{len(kn)} known objects", fontsize=8)
        c3 = [R for R in single["tracks"] if not R.get("known") and R["fit"].get("status") == "ok"
              and (R["fit"].get("dist") or {}).get("k_sig", 0) >= 3]
        dd = [R["fit"]["dist"]["au"] for R in c3]
        bins = np.arange(20, 66, 2.5)
        ax[1].hist(dd, bins=bins, color=ORANGE, edgecolor="white", linewidth=1)
        ax[1].hist([R["fit"]["dist"]["au"] for R in kn if R["fit"]["dist"].get("k_sig", 0) >= 3], bins=bins,
                   histtype="step", color=BLUE, lw=1.5)
        ax[1].set_xlabel("fitted distance (AU)")
        ax[1].set_ylabel("tracks")
        from matplotlib.ticker import MaxNLocator
        ax[1].yaxis.set_major_locator(MaxNLocator(integer=True))
        ax[1].set_title(f"unidentified, acceleration ≥ 3σ: {len(dd)} (orange); known ≥ 3σ (blue outline)", fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "p1_fig5_distance.png"), dpi=150, bbox_inches="tight")
        plt.close(fig)
    # candidates table
    with open(os.path.join(FIG, "p1_candidates.md"), "w") as fh:
        fh.write("| 名称 | 层 | 历元 | VIS | 速度 \"/h | 距离 AU（1σ；弯曲 <3σ 只给下限） | NISP Y/J/H S/N | 备注 |\n|---|---|---|---|---|---|---|---|\n")
        for t in kept:
            d = (sing or {}).get("tracks", {}).get(t["name"]) or {}
            dist = d.get("dist") or t.get("dist") or {}
            src = "" if d else "（叠加图）"
            if (dist.get("k_sig") or 0) >= 3 and dist.get("au"):     # acceleration >= 3 sigma: an estimate
                ds = f"{dist['au']:.0f} ({dist['lo']:.0f}–{dist['hi']:.0f})" if dist.get("hi") else f"{dist['au']:.0f} (>{dist['lo']:.0f})"
            else:                                                     # otherwise only the 1-sigma lower bound
                ds = f">{dist['lo']:.0f}" if dist.get("lo") else "—"
            ds += src if ds != "—" else ""
            note = []
            if t.get("tentative_ident"):
                note.append("可能对应 " + t["tentative_ident"]["name"] + "（未确认）")
            if t["name"] in lowconf:
                note.append("第二层，各历元亮度不一致")
            if t["name"] in untestable:
                note.append("弧段内移动 < 0.4″，规则 1 无法检验，低可信度")
            ey = vet[t["name"]].get("eye", {}).get("why", "")
            if ey and not ey.startswith("point-like in every epoch") and t["name"] not in untestable:
                note.append(importlib.import_module("23_page1").NOTE_ZH.get(t["name"], ey))
            nis = ""
            if nisp and t["name"] in nisp["targets"]:      # S/N per band, all observations combined
                ns = importlib.import_module("23_page1").nisp_track(nisp, t["name"])
                nis = "/".join(f"{ns[b]['snr']:.0f}" if b in ns else "–" for b in "YJH")
            fh.write(f"| {t['name']} | {t['tier']} | {len(t['dets'])} | {np.mean(t['mags']):.2f} | {t['rate']:.3f} | {ds} | "
                     f"{nis or '—'} | {'; '.join(note)} |\n")


if __name__ == "__main__":
    main()
