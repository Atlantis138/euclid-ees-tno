#!/usr/bin/env python3
"""Build the JSON data files used by the GitHub Pages site (site/data/).

Reads only archived result files under archive/euclid-ees/ and writes derived,
display-ready summaries. It performs no new scientific analysis: every number
is copied from an archived result, except the orbit drawing, which is a plain
two-body propagation of the archived final state vector (illustration only).

Usage:  python3 tools/build_site_data.py
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "archive" / "euclid-ees"
OUT = ROOT / "site" / "data"

DECAM_EN = {  # Phase 2 DECam outcome labels (original Chinese -> English)
    "太暗": "too faint",
    "假象": "artefact",
    "无覆盖": "no coverage",
    "应可见但未见": "should be visible, not seen",
    "再发现": "rediscovery (doubtful: gate failed)",
    "存疑": "doubtful",
}


def load(p):
    return json.loads((A / p).read_text())


def r(x, n=3):
    return None if x is None else round(float(x), n)


def candidates():
    tracks = load("data/phase1_tracks.json")["tracks"]
    vet = load("data/phase1_vet.json")["tracks"]
    vet = {v["name"]: v for v in vet} if isinstance(vet, list) else vet
    p2 = load("data/phase2.json")["tracks"]
    single = {t["name"]: t.get("fit") or {} for t in load("data/single_phase1.json")["tracks"]}
    rows = []
    for t in tracks:
        name = t["name"]
        v = vet.get(name, {})
        g = p2.get(name, {})
        s = single.get(name, {})
        sd = s.get("dist") if s.get("status") == "ok" else None
        mags = [m for m in t.get("mags") or [] if m is not None]
        ident = t.get("ident") or {}
        if t["status"] == "identified":
            verdict = "known"
        else:
            verdict = v.get("verdict", "unknown")
        decam = g.get("decam")
        rows.append({
            "name": name,
            "status": verdict,  # known / kept / rejected
            "known_as": ident.get("name") if ident else None,
            "tier": t["tier"],
            "tile": t.get("tile"),
            "ra": r(t["ra0"], 4), "dec": r(t["dec0"], 4),
            "vis": r(sorted(mags)[len(mags) // 2], 2) if mags else None,
            "rate": r(t["rate"], 3), "pa": r(t["pa"], 1),
            "n_ep": len(t.get("dets") or []),
            "d_stack": r(t["dist"]["au"], 1) if t["dist"]["k_sig"] >= 3 else None,
            "d_single": r(sd["au"], 1) if sd and sd.get("k_sig", 0) >= 3 else None,
            "d_single_lo": r(sd["lo"], 1) if sd and sd.get("k_sig", 0) >= 3 else None,
            "d_single_hi": r(sd["hi"], 1) if sd and sd.get("k_sig", 0) >= 3 and sd.get("hi") else None,
            "k_sig": r(sd["k_sig"], 1) if sd else None,
            "grade": g.get("grade"),
            "nisp": None if not g else ("support" if g.get("nisp_support") else "no support"),
            "nisp_bin_valid": g.get("nisp_bin_valid"),
            "decam": DECAM_EN.get(decam, decam) if decam else None,
        })
    return rows


def kepler_orbit():
    """Two-body propagation of the 2016-2023 fit state (illustration only).

    The project quotes only the 2016-2023 arc (owner decision R-02, rule O-09), so the
    drawing uses that fit, not Codex's 2004-2023 fit.
    """
    st = load("subaru/des/results/joint/refit_state_source.json")
    t0 = st["t0_tdb"]
    x = st.get("state") or st.get("state_au_au_per_day") or st.get("x")
    if x is None:
        x = next(v for v in st.values() if isinstance(v, list) and len(v) == 6)
    k2 = 0.01720209895 ** 2
    eps = math.radians(23.4392911)
    # equatorial -> ecliptic
    def ecl(v):
        return [v[0], math.cos(eps) * v[1] + math.sin(eps) * v[2], -math.sin(eps) * v[1] + math.cos(eps) * v[2]]
    rv, vv = ecl(x[:3]), ecl(x[3:])
    rn = math.sqrt(sum(c * c for c in rv))
    v2 = sum(c * c for c in vv)
    a = 1.0 / (2.0 / rn - v2 / k2)
    n = math.sqrt(k2 / a ** 3)

    def step(dt, rv, vv, h=5.0):
        # RK4 two-body integration in days (adequate for an illustration)
        def acc(p):
            d = math.sqrt(sum(c * c for c in p)) ** 3
            return [-k2 * c / d for c in p]
        steps = max(1, int(abs(dt) / h))
        hh = dt / steps
        p, q = list(rv), list(vv)
        for _ in range(steps):
            a1 = acc(p); k1p = q
            p2 = [p[i] + 0.5 * hh * k1p[i] for i in range(3)]; q2 = [q[i] + 0.5 * hh * a1[i] for i in range(3)]
            a2 = acc(p2)
            p3 = [p[i] + 0.5 * hh * q2[i] for i in range(3)]; q3 = [q[i] + 0.5 * hh * a2[i] for i in range(3)]
            a3 = acc(p3)
            p4 = [p[i] + hh * q3[i] for i in range(3)]; q4 = [q[i] + hh * a3[i] for i in range(3)]
            a4 = acc(p4)
            p = [p[i] + hh / 6 * (k1p[i] + 2 * q2[i] + 2 * q3[i] + q4[i]) for i in range(3)]
            q = [q[i] + hh / 6 * (a1[i] + 2 * a2[i] + 2 * a3[i] + a4[i]) for i in range(3)]
        return p, q

    period = 2 * math.pi / n
    full = []
    p, q = rv, vv
    m = 180
    for i in range(m + 1):
        full.append([r(p[0], 3), r(p[1], 3)])
        p, q = step(period / m, p, q, h=20.0)
    jd = lambda y: 2451545.0 + (y - 2000.0) * 365.25
    epochs = [(2003.89, "2003"), (2004.62, "2004"), (2016.8, "2016"), (2017.8, "2017"), (2018.8, "2018"),
              (2019.75, "2019"), (2020.79, "2020"), (2023.99, "2023"), (2024.85, "2024"), (2025.3, "2025")]
    pts = []
    for y, lab in epochs:
        p, _ = step(jd(y) - t0, rv, vv)
        pts.append({"label": lab, "x": r(p[0], 3), "y": r(p[1], 3), "r": r(math.sqrt(sum(c * c for c in p)), 2)})
    arc = []
    for k in range(0, 46):
        y = 2003.5 + 0.5 * k
        p, _ = step(jd(y) - t0, rv, vv, h=20.0)
        arc.append([round(y, 1), r(p[0], 3), r(p[1], 3)])
    return {"arc": arc, "osculating_a_au": r(a, 3), "period_yr": r(period / 365.25, 1), "t0_tdb": t0, "orbit": full, "epochs": pts,
            "note": "Two-body propagation of the archived 2016-2023 fit state "
                    "(subaru/des/results/joint/refit_state_source.json), ecliptic projection. "
                    "The osculating heliocentric a differs from the fitted a = 43.077 AU because of the frame; use the fit. "
                    "Illustration only. Positions before 2016 are extrapolations; the project does not claim them (R-02, O-09)."}


def controls():
    a2 = load("review574/results/r3_posthoc_A2.json")
    ha2 = load("review574/results/r3_subaru_HA2_blanks.json")
    cf = load("review574/results/r3_cfht_stack_veto.json")
    contam = {c["i"] for c in ha2["contaminated"]}
    return {
        "des_A2": {
            "true": r(a2["true"]["M"], 2), "s": r(a2["true"]["s"], 3),
            "blank": {k: r(a2["blank"][k], 2) for k in ("median", "q95", "q99")},
            "n_blank": a2["blank"]["n_triples"], "p": a2["blank"]["p_ge_true"],
            "wrong": {k: r(v["M"], 2) for k, v in a2["wrong"].items()},
            "note": "Post hoc (review574/R3_PROTOCOL.md §A2). Minimum per-season S/N at a common distance s.",
        },
        "subaru_HA2": {
            "true": r(ha2["M_true"], 2),
            # M = -inf occurs for some blank windows (as stored in the archived file); kept as a count
            "clean": sorted(r(b["M"], 2) for b in ha2["blanks"] if b["i"] not in contam and math.isfinite(b["M"])),
            "clean_nonfinite": sum(1 for b in ha2["blanks"] if b["i"] not in contam and not math.isfinite(b["M"])),
            "clean_median": r(ha2["clean_M_median"], 2), "clean_max": r(ha2["clean_M_max"], 2),
            "contaminated": [{"M": r(c["M"], 2), "perp": c["perp"]} for c in ha2["contaminated"]],
            "note": ha2["note"],
        },
        "cfht_stack": [
            {"year": y, "snr": r(v["snr"], 1), "blank_median": r(v["blank_median"], 1),
             "blank_q95": r(v["blank_q95"], 1), "p": r(v["p_blank_ge"], 4), "n_blank": v["n_blank"],
             "offset": v["offset_arcsec"]}
            for y, v in sorted(cf.items())
        ],
    }


def survey():
    p2 = load("data/phase2.json")
    bins = []
    for b in p2["nisp_bins"]:
        lo, hi = b["bin"]
        bins.append({"bin": f"{lo:.1f}–{hi:.1f}", "valid": b["valid"],
                     "p_obs": r(b["p_obs"], 3), "n_real": b["n_real"],
                     "p_b": r(b["p_b"], 3), "n_blank": b["n_blank"],
                     "p_r": r(b["p_r"], 3), "n_inj": b["n_inj"],
                     "purity": r(b["purity"], 2)})
    vet = load("data/phase1_vet.json")["counts"]
    decam = {DECAM_EN.get(k, k): v for k, v in p2["decam_counts"].items()}
    return {"nisp_bins": bins, "grades": p2["counts"], "vet": vet, "decam": decam}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cands = candidates()
    (OUT / "candidates.json").write_text(json.dumps(cands, separators=(",", ":"), allow_nan=False))
    viz = {"orbit": kepler_orbit(), "controls": controls(), "survey": survey(),
           "source": "Generated by tools/build_site_data.py from archive/euclid-ees/ (read-only)."}
    (OUT / "viz.json").write_text(json.dumps(viz, indent=1, allow_nan=False))
    print(f"candidates: {len(cands)} rows; viz.json written; osculating a = {viz['orbit']['osculating_a_au']} AU")


if __name__ == "__main__":
    main()
