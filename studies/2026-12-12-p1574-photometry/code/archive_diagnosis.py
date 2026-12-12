"""R-03 archive-level diagnosis: no pixels, only archived JSON results.

1. Review574 DES colour-term convention vs Codex (sign check) and its effect on the
   inverse-variance season flux, using the review's own per-chip depth5_r as weights.
2. Codex DES selection (Eddington) bias: measured vs expected S/N for an r = 24.3 source.

Usage: python3 archive_diagnosis.py --repo /path/to/euclid-ees-tno --out results/
"""
import argparse, json, math, os, statistics as st

ap = argparse.ArgumentParser()
ap.add_argument("--repo", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--r-true", type=float, default=24.3, help="r of P1-574 from the other epochs")
a = ap.parse_args()
A = os.path.join(a.repo, "archive", "euclid-ees")
J = lambda p: json.load(open(os.path.join(A, p)))
out = {"inputs": [], "r_true_assumed": a.r_true}

# ---------------------------------------------------------------- 1. review colour terms
# review574/code/r3_des.py: col = {"r": 0, "i": -0.25, "g": 0.6}; mag_r = 30 - 2.5 log10(f * 10^(-0.4 (zp-30)) * 10^(-0.4 col))
#   => m_r = m_band + col, i.e. r - i = -0.25 and r - g = +0.6 (g - r = -0.6): both signs inverted
# subaru/validation/code/imaging.py (Codex): COLORS = {"g": .65, "i": -.25}; zp_r = zp_band - COLORS => m_r = m_band - COLORS
#   => r - i = +0.25, g - r = +0.65: physical sign for a red TNO.
REV_COL = {"r": 0.0, "i": -0.25, "g": 0.6}
out["colour_convention"] = {
    "review_m_r_minus_m_band": REV_COL, "review_implied": {"r-i": -0.25, "g-r": -0.6},
    "codex_implied": {"r-i": 0.25, "g-r": 0.65},
    "source": ["archive/euclid-ees/review574/code/r3_des.py (Chip.__init__)", "archive/euclid-ees/subaru/validation/code/imaging.py COLORS"]}

def season_bias(chips, gr, ri, sign_fixed=False):
    """Ratio (review r-equivalent flux)/(true r flux) of an inverse-variance mean over chips.
    Weights from the review's own depth5_r (its noise in its r-equivalent units)."""
    num = den = 0.0
    for c in chips:
        b = c["band"]
        true_r_minus_band = {"r": 0.0, "i": ri, "g": -gr}[b]
        col = REV_COL[b] if not sign_fixed else -REV_COL[b]
        sig_used = 10 ** (-0.4 * c["depth5_r"])           # review noise in its units
        if sign_fixed:                                   # rescale noise to the corrected units
            sig_used *= 10 ** (-0.4 * (col - REV_COL[b]))
        ratio = 10 ** (-0.4 * col) / 10 ** (-0.4 * true_r_minus_band)   # measured / true r flux
        w = 1 / sig_used ** 2
        num += w * ratio; den += w
    return num / den

scan = J("review574/results/r3_scan_true_A1.json")
rev = {}
for se in ("2016", "2017", "2018"):
    r = scan["seasons"][se]
    chips = r["chips"]
    rec = {"bands": {b: sum(c["band"] == b for c in chips) for b in "gri"}, "fwhm_median_arcsec": r["fwhm"], "peak": r["peak"]}
    sig = r["fwhm"] / 0.263 / 2.355
    if r["peak"] and r["peak"]["rmag"]:
        rec["peak_total_mag_median_fwhm"] = r["peak"]["rmag"] - 2.5 * math.log10(2 * math.pi * sig * sig)
    rec["bias_mag"] = {}
    for gr in (0.65, 0.9, 1.0):
        for ri in (0.25, 0.35):
            k = f"g-r={gr},r-i={ri}"
            bug = season_bias(chips, gr, ri)
            fix = season_bias(chips, gr, ri, sign_fixed=True)
            rec["bias_mag"][k] = {"as_coded": -2.5 * math.log10(bug), "sign_fixed": -2.5 * math.log10(fix)}
    rev[se] = rec
out["review_season_colour_bias"] = rev
out["review_season_colour_bias_note"] = ("Positive = review r too faint. All chips of the season used as weights; the chips that "
    "actually covered the peak position and the template variance term are not stored, so this is approximate.")
out["inputs"].append("archive/euclid-ees/review574/results/r3_scan_true_A1.json")

# same exposures, both pipelines: 5-sigma depths
cod = {}
for y in ("2016", "2018"):
    for c in J(f"subaru/des/results/analysis-{y}/calibration.json"):
        cod.setdefault(c["source"], []).append(c)
    out["inputs"].append(f"archive/euclid-ees/subaru/des/results/analysis-{y}/calibration.json")
rv = {}
for se, r in scan["seasons"].items():
    for c in r["chips"]:
        rv.setdefault(c["file"].split("_ooi")[0], []).append(c)
pairs = []
for k in sorted(set(cod) & set(rv)):
    pairs.append({"exposure": k, "band": cod[k][0]["band"],
                  "codex_depth5_r": st.median(c["five_sigma_r_equiv"] for c in cod[k]),
                  "review_depth5_r": st.median(c["depth5_r"] for c in rv[k]),
                  "codex_zp_LS": st.median(c["zeropoint_ab"] for c in cod[k]),
                  "header_MAGZERO": cod[k][0]["independent_header_zp"], "review_zp": rv[k][0]["zp"]})
    pairs[-1]["review_minus_codex"] = pairs[-1]["review_depth5_r"] - pairs[-1]["codex_depth5_r"]
out["same_exposure_depths"] = pairs
for b in "ri":
    v = [p["review_minus_codex"] for p in pairs if p["band"] == b]
    out[f"same_exposure_depth_offset_median_{b}"] = st.median(v) if v else None

# ---------------------------------------------------------------- 2. Codex selection bias
codex = []
for y, f in (("2016", "subaru/des/results/forced-2016/measurements.json"), ("2018", "subaru/des/results/forced-2018/measurements.json")):
    out["inputs"].append("archive/euclid-ees/" + f)
    for m in J(f)["measurements"]:
        fd = m.get("fixed_direct") or {}
        if not fd.get("r_equiv"):
            continue
        snr = fd["local_flux_snr"]
        exp = snr * 10 ** (-0.4 * (a.r_true - fd["r_equiv"]))
        codex.append({"exposure": m["key"], "band": m["band"], "r_equiv_at_peak": fd["r_equiv"], "snr": snr,
                      "expected_snr_if_r_true": exp, "excess_sigma": snr - exp})
out["codex_forced_at_selected_peak"] = codex
for y in ("2016", "2018"):
    s = J(f"subaru/des/results/analysis-{y}/scan.json")
    pk = s["best_peaks"][0]
    inj = J(f"subaru/des/results/analysis-{y}/pixel_injection.json")["strata"]
    out[f"codex_scan_{y}"] = {"joint_snr": pk["joint_snr"], "mag_r_equiv": pk["mag_r_equiv"],
        "median_joint_depth5": s["median_5sigma_r_equiv"], "max_expected_snr_r2436": s["maximum_expected_snr_r2436"],
        "median_expected_snr_r_true": 5 * 10 ** (-0.4 * (a.r_true - s["median_5sigma_r_equiv"])),
        "injection_24.36": inj["24.36"], "injection_24.9": inj["24.9"]}
    e = out[f"codex_scan_{y}"]
    e["excess_sigma_vs_median"] = pk["joint_snr"] - e["median_expected_snr_r_true"]
    e["excess_sigma_vs_max"] = pk["joint_snr"] - e["max_expected_snr_r2436"]

os.makedirs(a.out, exist_ok=True)
json.dump(out, open(os.path.join(a.out, "archive_diagnosis.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ("inputs",)}, indent=1))
