#!/usr/bin/env python3
"""Build the JSON data files used by the GitHub Pages site (site/data/).

Builds survey summaries from the read-only archive and draws the current
P1-574 solution using its heliocentric elements. The drawing is illustrative.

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
    # Use the same rounded mean as 27_nisp.py for Phase 2 bin membership.
    mean_vis = {t["name"]: t["vis"] for t in load("data/page1.json")["tracks"]}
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
            "vis_phase2": mean_vis[name],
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
    """Project the adopted J2000 ecliptic elements into the ecliptic plane."""
    source = ROOT / "orbits" / "p1574.json"
    st = json.loads(source.read_text())
    (OUT / "p1574_orbit.json").write_bytes(source.read_bytes())
    t0 = st["t0_tdb"]
    a, e, *angles = st["elements"]
    inc, node, peri, mean = map(math.radians, angles)
    n = 0.01720209895 / a**1.5

    def step(dt):
        m = mean + n * dt
        E = m
        for _ in range(6):
            E -= (E - e * math.sin(E) - m) / (1 - e * math.cos(E))
        x = a * (math.cos(E) - e)
        y = a * math.sqrt(1 - e**2) * math.sin(E)
        u = x * math.cos(peri) - y * math.sin(peri)
        v = x * math.sin(peri) + y * math.cos(peri)
        return (u * math.cos(node) - v * math.cos(inc) * math.sin(node),
                u * math.sin(node) + v * math.cos(inc) * math.cos(node),
                v * math.sin(inc))

    period = 2 * math.pi / n
    full = [[r(x, 3) for x in step(i * period / 180)[:2]] for i in range(181)]
    jd = lambda y: 2451545.0 + (y - 2000.0) * 365.25
    epochs = [(2003.89, "2003"), (2004.62, "2004"), (2006.63, "2006"), (2010.84, "2010"), (2016.8, "2016"), (2017.8, "2017"), (2018.8, "2018"),
              (2019.835, "2019"), (2020.79, "2020"), (2023.99, "2023"), (2024.85, "2024"), (2025.3, "2025")]
    pts = []
    for y, lab in epochs:
        p = step(jd(y) - t0)
        pts.append({"label": lab, "x": r(p[0], 3), "y": r(p[1], 3), "r": r(math.sqrt(sum(c * c for c in p)), 2)})
    arc = []
    for k in range(0, 46):
        y = 2003.5 + 0.5 * k
        p = step(jd(y) - t0)
        arc.append([round(y, 1), r(p[0], 3), r(p[1], 3)])
    return {"arc": arc, "osculating_a_au": r(a, 3), "period_yr": r(period / 365.25, 1), "t0_tdb": t0, "orbit": full, "epochs": pts,
            "solution": st["solution"],
            "note": "Illustrative two-body projection from orbits/p1574.json. Only 2016, 2018, 2019, 2020 and 2023 enter B."}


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
                     "p_obs": r(b["p_obs"], 3), "n_real": b["n_real"], "k_real": b["k_real"],
                     "p_b": r(b["p_b"], 3), "n_blank": b["n_blank"], "k_blank": b["k_blank"],
                     "p_r": r(b["p_r"], 3), "n_inj": b["n_inj"], "k_inj": b["k_inj"],
                     "purity": r(b["purity"], 2)})
    vet = load("data/phase1_vet.json")["counts"]
    decam = {DECAM_EN.get(k, k): v for k, v in p2["decam_counts"].items()}
    return {"nisp_bins": bins, "grades": p2["counts"], "vet": vet, "decam": decam}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cands = candidates()
    (OUT / "candidates.json").write_text(json.dumps(cands, separators=(",", ":"), allow_nan=False))
    viz = {"orbit": kepler_orbit(), "controls": controls(), "survey": survey(),
           "source": "Generated by tools/build_site_data.py from the archive and orbits/p1574.json."}
    (OUT / "viz.json").write_text(json.dumps(viz, indent=1, allow_nan=False))
    print(f"candidates: {len(cands)} rows; viz.json written; osculating a = {viz['orbit']['osculating_a_au']} AU")


if __name__ == "__main__":
    main()
