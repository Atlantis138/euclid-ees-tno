"""PLAN_EXT: collect A-D into data/ext.json and make the figures.

usage: python3 ext_report.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np                 # noqa: E402

from common import DATA, WORK, load, log, save   # noqa: E402
from ext_common import tracks               # noqa: E402

BC = os.path.join(WORK, "bc")
FIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures")
KNOWN = {0: "2013 SE106", 10: "2015 RM279", 14: "2015 RN280", 20: "2003 QT91"}
CAND = [19, 9, 11, 3, 1, 2, 12, 13, 15, 16, 17, 18, 21, 22]
THEMES = {
    "light": dict(BLUE="#257de0", ORANGE="#f47230", GRAY="#9c9c9c", INK="#191919", INK2="#666666", BG="#ffffff", CMAP="gray_r"),
    "dark": dict(BLUE="#338ced", ORANGE="#e76624", GRAY="#5d6879", INK="#e8ecf2", INK2="#9aa5b5", BG="#0e1420", CMAP="gray"),
}
BLUE = ORANGE = GRAY = INK = INK2 = BG = CMAP = None


def theme(name):
    global BLUE, ORANGE, GRAY, INK, INK2, BG, CMAP
    t = THEMES[name]
    BLUE, ORANGE, GRAY, INK, INK2, BG, CMAP = (t[k] for k in ("BLUE", "ORANGE", "GRAY", "INK", "INK2", "BG", "CMAP"))
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRAY, "axes.labelcolor": INK, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                         "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG, "text.color": INK,
                         "font.sans-serif": ["Noto Sans CJK SC", "WenQuanYi Zen Hei", "DejaVu Sans"]})


def jl(p):
    return json.load(open(p)) if os.path.exists(p) else None


def part_b():
    out, ok = [], 0
    for n, name in KNOWN.items():
        d = jl(os.path.join(BC, f"known_{n}.json"))
        if d is None:
            out.append(dict(n=n, name=name, missing=True))
            continue
        rec = d["recover_r"]["found"]
        p = d.get("parallax")
        z = None
        if p:
            sc = np.hypot(p["sigma"], d["delta_horizons_sigma"])
            z = (p["delta_tref"] - d["delta_horizons"]) / sc
        passed = bool(rec and z is not None and abs(z) <= 2)
        ok += passed
        out.append(dict(n=n, name=name, recovered=rec, snr_r=round(d["recover_r"]["snr"], 1) if d["recover_r"].get("snr") is not None else None,
                        snr_ri=round(d["recover_ri"]["snr"], 1) if d["recover_ri"].get("snr") is not None else None, o_c_arcsec=[round(v, 3) for v in d["recover_r"]["o_c_arcsec"]] if d["recover_r"].get("o_c_arcsec") else None,
                        mag_r=round(d["recover_r"]["mag"], 2) if d["recover_r"].get("mag") else None,
                        V_horizons=d["recover_r"]["V_horizons"], vis=tracks()[n]["vis"],
                        parallax_au=round(p["delta_tref"], 3) if p else None, parallax_sigma=round(p["sigma"], 3) if p else None,
                        sigma_centroid_mas=round(p["sigma_centroid_mas"], 1) if p else None,
                        arcsec_per_au=round(p["arcsec_per_au"], 3) if p else None,
                        line_peak_snr=round(d["line_ri"]["best"]["line_snr"], 1) if d["line_ri"]["best"] else None,
                        line_peak_perp_arcsec=round(d["line_ri"]["best"]["perp_arcsec"], 3) if d["line_ri"]["best"] else None,
                        n_vetoed=len(d["line_ri"]["vetoed"]),
                        parallax_r_au=round(d["parallax_r"]["delta_tref"], 3) if d.get("parallax_r") else None,
                        horizons_au=round(d["delta_horizons"], 4), horizons_sigma=round(d["delta_horizons_sigma"], 4),
                        z=round(z, 2) if z is not None else None, phase0_curvature_au=tracks()[n]["dist_au"],
                        passed=passed))
    ref = jl(os.path.join(BC, "known_20_vetoed_peaks.json"))
    if ref:
        # reference only (not counted): the static-vetoed peak of 2003 QT91 that lies at the predicted spot
        o = [x for x in out if x["n"] == 20][0]
        pk = min(ref, key=lambda v: abs(v["perp"]))
        o["vetoed_peak_reference"] = dict(line_snr=round(pk["line_snr"], 1), perp_arcsec=round(pk["perp"], 3),
                                          delta_au=round(pk["delta"], 3), sigma=round(pk["sigma"], 3),
                                          note="blended with a static source; not counted in B")
    return dict(objects=out, n_pass=ok, passed=ok >= 3)


def part_c(b_passed):
    res, fake_hits, fake_n = [], 0, 0
    for n in CAND:
        d = jl(os.path.join(BC, f"cand_{n}.json"))
        if d is None:
            res.append(dict(n=n, missing=True))
            continue
        fk = [f for f in d["fakes"] if "hit" in f]
        h = sum(f["hit"] for f in fk)
        fake_hits += h
        fake_n += len(fk)
        res.append(dict(n=n, d=d, fake_hits=h, fake_n=len(fk)))
    p = fake_hits / fake_n if fake_n else None
    best = [f["best_snr"] or 0 for r in res if not r.get("missing") for f in r["d"]["fakes"] if "hit" in f]
    post = dict(n=len(best), fake_best_snr_ge_5_63=sum(b >= 5.63 for b in best), fake_best_snr_ge_6_18=sum(b >= 6.18 for b in best),
                note="D12, reference only: fake lines whose best non-static peak reaches #19's S/N (r+i 5.63, r+i+z 6.18)")
    out = []
    for r in res:
        if r.get("missing"):
            out.append(r)
            continue
        d, n = r["d"], r["n"]
        vis = d["vis"]
        b = d["line_ri"]["best"]
        item = dict(n=n, vis=vis, priority=n in (19, 9, 11, 3), fake_hits=r["fake_hits"], fake_n=r["fake_n"],
                    coverage=round(d["line_ri"]["coverage"], 3), lim3_r_mag=round(d["line_ri"]["lim3_mag"], 2) if d["line_ri"]["lim3_mag"] else None,
                    max_line_snr=round(d["line_ri"]["max_line_snr"], 1), n_static_vetoed=len(d["line_ri"]["vetoed"]),
                    r_only_snr=round(d["line_r"]["best"]["line_snr"], 2) if d["line_r"]["best"] else None,
                    riz_snr=round(d["line_riz"]["best"]["line_snr"], 2) if d.get("line_riz") and d["line_riz"]["best"] else None,
                    riz_delta_au=round(d["parallax_riz"]["delta_tref"], 2) if d.get("parallax_riz") else None,
                    riz_delta_sigma=round(d["parallax_riz"]["sigma"], 2) if d.get("parallax_riz") else None,
                    riz_mag_r=round(d["mag_r_at_riz"], 2) if d.get("mag_r_at_riz") else None,
                    phase0_dist=tracks()[n]["dist_au"], phase0_dist_lo=tracks()[n]["dist_lo"], phase0_dist_hi=tracks()[n]["dist_hi"])
        if b:
            m = d.get("mag_r")
            item.update(snr=round(b["line_snr"], 2), snr2d=round(b["snr2d"], 2), perp_arcsec=round(b["perp_arcsec"], 3),
                        delta_au=round(d["parallax"]["delta_tref"], 2), delta_sigma=round(d["parallax"]["sigma"], 2),
                        mag_r=round(m, 2) if m else None, snr_r=round(d["snr_r"], 2) if d.get("snr_r") is not None else None,
                        r_minus_vis=round(m - vis, 2) if m else None, pos=d["pos"], static=b.get("static"))
            fails = []
            if not (m and abs(m - vis) < 1):
                fails.append("亮度")
            if p is None or p >= 0.05:
                fails.append("合并误报率")
            if r["fake_hits"] > 1:
                fails.append("本候选假线")
            if not b_passed:
                fails.append("B 未通过")
            item["fails"] = fails
            item["status"] = "DECam 确认" if not fails else "存疑（" + "、".join(fails) + "）"
        else:
            exp_r = vis
            deep = item["lim3_r_mag"] is not None and item["lim3_r_mag"] > exp_r
            item["status"] = "未确认" if deep else "未确认（DECam 深度不足）"
        out.append(item)
    return dict(candidates=out, fake_hits=fake_hits, fake_n=fake_n, p_false=round(p, 4) if p is not None else None,
                post_hoc_D12=post)


def part_d():
    ph = load("phase0.json")["motion"]
    T = tracks()
    cands = [t for t in T.values() if not t["ident"]]
    area = ph["area_ge3_deg2"]
    ul = 3.0 / (4 * area)
    d1 = dict(null_tracks_le_1_per_run=ph["null_tracks_rate_le_1"],
              bins={"VIS<25.5": dict(null_tracks=0, ul95_per_deg2=round(ul, 2),
                                     n_candidates=sum(t["vis"] < 25.5 for t in cands),
                                     candidates_per_deg2=round(sum(t["vis"] < 25.5 for t in cands) / area, 1)),
                    "VIS>=25.5": dict(null_tracks=0, ul95_per_deg2=round(ul, 2),
                                      n_candidates=sum(t["vis"] >= 25.5 for t in cands),
                                      candidates_per_deg2=round(sum(t["vis"] >= 25.5 for t in cands) / area, 1))},
              note="phase-0 null tests had 0 tracks at <=1\"/h in all four runs, so both bins are 0; "
                   "UL = 3.0 / (4 runs x 0.877 deg2). The source catalogues are gone, so no finer test is possible here.")
    d2 = load("ext_d2_nisp.json") if os.path.exists(os.path.join(DATA, "ext_d2_nisp.json")) else None
    d3 = load("ext_d3_ghost.json")
    return dict(d1=d1, d2=None if d2 is None else {k: v for k, v in d2.items() if k not in ("fakes",)}, d3=dict(
        verdict=d3["verdict"], closest_vector_diff_arcsec=d3["closest_pairs"][0]["diff_arcsec"],
        n_bright=d3["n_bright_stars"],
        check2_angles={n: [s["angle_deg"] for s in v["steps"]] for n, v in d3["check2"].items()}))


def fig_distance(B):
    obs = [o for o in B["objects"] if o.get("parallax_au") or o.get("vetoed_peak_reference")]
    fig, ax = plt.subplots(figsize=(5.2, 2.8))
    for k, o in enumerate(obs):
        y = len(obs) - 1 - k
        ref = o.get("vetoed_peak_reference")
        if ref:
            ax.errorbar(ref["delta_au"] - o["horizons_au"], y, xerr=ref["sigma"], fmt="o", mfc="none", color=GRAY, ms=5, lw=1.2,
                        capsize=0)
            ax.text(0, y + 0.28, f"{o['name']}  Horizons {o['horizons_au']:.2f} AU   与静止源混合、不计入（空心）"
                    f" {ref['delta_au']:.2f} ± {ref['sigma']:.2f}", ha="center", fontsize=7.5, color=INK2)
            continue
        ax.errorbar(o["parallax_au"] - o["horizons_au"], y, xerr=o["parallax_sigma"], fmt="o", color=BLUE, ms=5, lw=1.5,
                    capsize=0)
        ax.text(ax.get_xlim()[0] if False else 0, y + 0.28, f"{o['name']}  Horizons {o['horizons_au']:.2f} AU   "
                f"Euclid–DECam 视差 {o['parallax_au']:.2f} ± {o['parallax_sigma']:.2f}", ha="center", fontsize=7.5, color=INK)
    ax.axvline(0, color=GRAY, lw=1)
    ax.set_yticks([])
    ax.set_ylim(-0.6, len(obs) - 0.2)
    lim = 0.4
    ax.set_xlim(-lim, lim)
    ax.set_xlabel("视差距离 − Horizons 距离（AU），误差棒为 1σ")
    ax.set_title("已知 TNO：只用 Euclid 轨迹 + DECam 位置测出的距离", fontsize=9.5, color=INK)
    ax.spines["left"].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUTP("ext_fig2_distance.png"), dpi=200)
    plt.close(fig)


def fig_profiles(B, C):
    """S/N along the parallax line vs distance for the known TNOs and the four priority candidates."""
    items = [("known", n, KNOWN[n]) for n in KNOWN] + [("cand", n, f"候选 #{n}") for n in (19, 9, 11, 3)]
    fig, axs = plt.subplots(len(items), 1, figsize=(5.6, 1.0 * len(items) + 0.6), sharex=True)
    for ax, (kind, n, lab) in zip(axs, items):
        p = os.path.join(BC, f"{kind}_{n}.npz")
        j = jl(os.path.join(BC, f"{kind}_{n}.json"))
        if not os.path.exists(p) or j is None:
            ax.set_visible(False)
            continue
        z = np.load(p)
        D = 1 / z["inv"]
        ax.plot(D, z["snr_prof"], color=GRAY, lw=1)
        for v in j["line_ri"]["vetoed"]:
            ax.plot(1 / z["inv"][v["j"]], v["line_snr"], "x", color=INK2, ms=5)
        if j["line_ri"]["best"]:
            b = j["line_ri"]["best"]
            ax.plot(1 / z["inv"][b["j"]], b["line_snr"], "o", color=BLUE if kind == "known" else ORANGE, ms=6)
        if kind == "known":
            ax.axvline(j["delta_horizons"], color=BLUE, lw=1, ls=":")
        ax.axhline(4, color=GRAY, lw=0.8, ls="--")
        ax.set_xscale("log")
        ax.set_ylim(-4, 15)
        ax.text(0.01, 0.82, lab, transform=ax.transAxes, fontsize=8, color=INK)
        ax.set_yticks([0, 4, 10])
    axs[-1].set_xlabel("试验距离 Δ（AU）")
    axs[len(items) // 2].set_ylabel("r+i 叠加图沿视差线的 S/N")
    axs[0].set_title("沿视差线的 S/N（× = 静止源剔除，● = 取用的峰，虚线 S/N=4，点线 Horizons 距离）", fontsize=8.5, color=INK)
    fig.tight_layout()
    fig.savefig(OUTP("ext_fig1_parallax_lines.png"), dpi=200)
    plt.close(fig)


def fig_stamps(B, C):
    """Euclid VIS stamp (phase-0 PNG) next to the DECam r+i stack at the found position."""
    import matplotlib.image as mpimg
    rows = [("known", o["n"], o["name"]) for o in B["objects"] if o.get("parallax_au")]
    rows += [("cand", c["n"], f"#{c['n']}") for c in C["candidates"] if c.get("snr")]
    if not rows:
        return
    T = tracks()
    fig, axs = plt.subplots(len(rows), 2, figsize=(3.4, 1.55 * len(rows) + 0.3))
    axs = np.atleast_2d(axs)
    for (kind, n, lab), (a1, a2) in zip(rows, axs):
        ep = T[n]["epochs"]
        im = mpimg.imread(os.path.join(os.path.dirname(FIG), ep[len(ep) // 2]["img"]))
        a1.imshow(im, cmap="gray")
        a1.set_title(f"{lab} Euclid VIS 6″", fontsize=7)
        z = np.load(os.path.join(BC, f"{kind}_{n}.npz"))["ri"]
        h = z.shape[0] // 2
        s = z[h - 30:h + 31, h - 30:h + 31]
        v = np.percentile(s, [5, 99.5])
        a2.imshow(s, origin="lower", cmap=CMAP, vmin=v[0], vmax=v[1])
        a2.plot([30], [30], marker="o", mfc="none", mec=ORANGE, ms=14, mew=1)
        a2.set_title(f"DECam r+i 12″（视差线上的峰）", fontsize=7)
        for a in (a1, a2):
            a.set_xticks([])
            a.set_yticks([])
    fig.tight_layout()
    fig.savefig(OUTP("ext_fig3_stamps.png"), dpi=200)
    plt.close(fig)


def main():
    B = part_b()
    C = part_c(B["passed"])
    Dd = part_d()
    A = load("mpc_match.json") if os.path.exists(os.path.join(DATA, "mpc_match.json")) else None
    calib = json.load(open(os.path.join(WORK, "decam", "calib.json")))
    ast = {k: dict(band=v["band"], exptime=v["exptime"], zp=round(v["zp"], 3), zp_hdr=v["magzero_hdr"], zp_n=v["zp_n"],
                   seeing=v["seeing"], photdpth=v["photdpth"],
                   astrometry_rms_mas_median=[round(float(np.median([c["rms_bright_mas"][i] for c in v["ccds"].values() if c])), 1) for i in (0, 1)])
           for k, v in sorted(calib.items())}
    final = {}
    T = tracks()
    for n, t in T.items():
        if t["ident"]:
            final[n] = "已知天体（" + t["ident"] + "）"
            continue
        st = None
        if A:
            a = [x for x in A["tracks"] if x["n"] == n][0]
            if a["status"] != "无对应":
                st = "已知天体？（" + a["status"] + "）"
        c = [x for x in C["candidates"] if x["n"] == n]
        if st is None:
            st = c[0].get("status") if c and not c[0].get("missing") else "不在 DECam P5 视场"
        if n in (12, 15) and Dd["d3"]["verdict"].get(str(n), Dd["d3"]["verdict"].get(n)):
            st = "存疑（疑似鬼像）"
        final[n] = st
    save("ext.json", dict(note="PLAN_EXT results; see EXT_REPORT.md. Nothing was submitted to the MPC.",
                          A=None if A is None else dict(n_sbdb=A["n_sbdb"], n_horizons=A["n_horizons"], itf_in_window_box=A["itf_in_window_box"],
                                                        status={x["n"]: x["status"] for x in A["tracks"]}),
                          decam_exposures=ast, B=B, C=C, D=Dd, final_status=final))
    global OUTP
    for th, d in (("light", FIG), ("dark", os.path.join(os.path.dirname(FIG), "img"))):
        theme(th)
        OUTP = lambda f, d=d: os.path.join(d, f)   # noqa: E731
        fig_distance(B)
        fig_profiles(B, C)
        fig_stamps(B, C)
    log("B pass", B["n_pass"], "C p_false", C["p_false"])
    for k, v in final.items():
        log(k, v)


if __name__ == "__main__":
    main()
