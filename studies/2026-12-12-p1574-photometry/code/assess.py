"""Apply the assessment rules of config/config.json to the combined photometry.

Primary reference: DECam 2023-12-31 measured with the same code (forced.py), same instrument and calibration.
Secondary references (archived values, other pipelines), reduced with the same geometry:
  Subaru 2020-10-14 r2 (Codex holdout, S/N 26), HSC-SSP 2019-11-01 g (six visits, 1" aperture, study
  2026-12-11-p1574-h200024; aperture correction -0.12 +- 0.06 assumed; g -> r with the fitted g-r),
  Euclid VIS 2023-12-30 (24.21; r = VIS + 0.28 +- 0.20 for g-r 0.9, r-i 0.35, i-z 0.15 assumed; RESULTS.md quotes a different rough VIS-R estimate, hence the wide error).

usage: python3 assess.py --config config/config.json --combined results/combined.json \
           --state $WORK/phot/nodes_state.json --kernel de440s.bsp --out results/assessment.json
"""
import argparse, json, math, sys
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).parent))
from combine import geometry

REPO = Path(__file__).resolve().parents[3]


def reduced(m, sig, utc, st, kernel, beta):
    (r, D, al), = geometry(st["state"], st["t0_tdb"], Time([utc], scale="utc"), kernel)
    return dict(mag=m, sigma=sig, utc=utc, r_au=r, delta_au=D, alpha_deg=al,
                H_r=m - 5 * math.log10(r * D) - beta * al)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--combined", type=Path, required=True)
    p.add_argument("--state", type=Path, required=True)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())
    C = json.loads(a.combined.read_text())
    st = json.loads(a.state.read_text())
    beta = C["beta"]
    rot = cfg["combine"]["rotation_allowance_mag"]
    out = dict(rules=cfg["assessment"], rotation_allowance_mag=rot, variants={})
    for variant in ("all", "exclude_flagged_neighbours"):
        V = C[variant]
        joint = V["des_joint_fitted_colours"]
        prior = V["des_joint_prior_colours"]
        gr = joint["g_r"]["value"]
        sgr = joint["g_r"]["sigma"]
        refs = {}
        # primary: DECam 2023 with the same code (fitted colours, DES joint fit)
        for tag, fitres in (("fitted_colours", joint), ("prior_colours", prior)):
            ep = fitres["epochs"]
            if "2023" in ep:
                refs[f"DECam 2023 (forced.py, {tag})"] = dict(H_r=ep["2023"]["H_r"], sigma=ep["2023"]["sigma_mag"], primary=tag == "prior_colours")
            if "2024" in ep:
                refs[f"DECam 2024 (forced.py, {tag})"] = dict(H_r=ep["2024"]["H_r"], sigma=ep["2024"]["sigma_mag"], primary=False)
        # Subaru 2020-10-14 r2
        acc = json.loads((REPO / "archive/euclid-ees/subaru/validation/results/accepted_astrometry.json").read_text())[0]
        s = reduced(acc["mag_ab"], math.hypot(1.0857 / 26.1, 0.05), acc["utc"], st, a.kernel, beta)
        refs["Subaru 2020-10-14 r2 (archived)"] = dict(H_r=s["H_r"], sigma=s["sigma"], primary=False, detail=s)
        # HSC 2019 g, six visits
        pix = json.loads((REPO / "studies/2026-12-11-p1574-h200024/results/pixels.json").read_text())["visits"]
        f = np.array([v["flux"] for v in pix.values()]); n = np.array([v["noise"] for v in pix.values()])
        w = 1 / n ** 2
        fm = float(np.sum(w * f) / np.sum(w)); sf = float(1 / math.sqrt(np.sum(w)))
        g_ap = 27.0 - 2.5 * math.log10(fm)
        g_tot = g_ap - 0.12
        sig = math.hypot(1.0857 * sf / fm, 0.06, 0.05)
        utc = sorted(v["expected"]["utc"] for v in pix.values())[len(pix) // 2]
        h = reduced(g_tot - gr, math.hypot(sig, sgr), utc, st, a.kernel, beta)
        h.update(g_aperture=g_ap, g_total=g_tot, g_r_used=gr)
        refs["HSC-SSP 2019-11-01 g -> r (archived pixels)"] = dict(H_r=h["H_r"], sigma=h["sigma"], primary=False, detail=h)
        e = reduced(24.21 + 0.28, math.hypot(0.05, 0.20), "2023-12-30T19:00:00", st, a.kernel, beta)
        refs["Euclid VIS 2023-12-30 -> r (archived)"] = dict(H_r=e["H_r"], sigma=e["sigma"], primary=False, detail=e)
        # DES values and z
        des = {"DES 2016-2018 (prior colours)": prior["epochs"]["DES"], "DES 2016-2018 (fitted colours)": joint["epochs"]["DES"]}
        for y in ("2016", "2017", "2018"):
            q = V["per_epoch_prior_colours"]["epochs"].get(y)
            if q:
                des[f"DES {y} (prior colours)"] = q
        tab = {}
        for dn, dv in des.items():
            for rn, rv in refs.items():
                z = (dv["H_r"] - rv["H_r"]) / math.sqrt(dv["sigma_mag"] ** 2 + rv["sigma"] ** 2 + rot ** 2)
                tab[f"{dn} vs {rn}"] = dict(dH=dv["H_r"] - rv["H_r"], z=z)
        prim = [k for k, v in refs.items() if v.get("primary")]
        verdict = None
        if prim:
            dv = des["DES 2016-2018 (prior colours)"]
            z = tab[f"DES 2016-2018 (prior colours) vs {prim[0]}"]["z"]
            snr = dv["snr"]
            verdict = ("R-03 resolved (|z| <= 2)" if abs(z) <= 2 else
                       "DES fainter (z > 3): association questionable" if (z > 3 or snr < 2) else
                       "DES brighter (z < -3)" if z < -3 else "unresolved tension (2 < |z| <= 3)")
            verdict = dict(primary_reference=prim[0], z=z, des_snr=snr, verdict=verdict)
        # weighted mean of all non-DES references (descriptive)
        nondes = [v for k, v in refs.items() if "fitted_colours" not in k]
        wm = sum(v["H_r"] / v["sigma"] ** 2 for v in nondes) / sum(1 / v["sigma"] ** 2 for v in nondes)
        out["variants"][variant] = dict(des=des, references=refs, comparisons=tab, verdict=verdict,
                                        colours=dict(g_r=joint["g_r"], r_i=joint["r_i"]),
                                        references_weighted_mean_H_r=wm)
    a.out.write_text(json.dumps(out, indent=1, default=float) + "\n")
    for variant, v in out["variants"].items():
        print("==", variant, v["verdict"])
        for k, q in v["des"].items():
            print("  ", k, "H_r %.2f +- %.2f" % (q["H_r"], q["sigma_mag"]))
        for k, q in v["references"].items():
            print("  ref", k, "H_r %.2f +- %.2f" % (q["H_r"], q["sigma"]))
        for k, q in v["comparisons"].items():
            if "prior colours) vs" in k and "DES 2016-2018" in k:
                print("  ", k, "dH %.2f z %.2f" % (q["dH"], q["z"]))


if __name__ == "__main__":
    main()
