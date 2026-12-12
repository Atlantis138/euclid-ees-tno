"""Colour-free comparison: per band and epoch, the inverse-variance mean reduced flux (beta = 0.14) -> H_band."""
import argparse, json, math
from pathlib import Path
import numpy as np
p = argparse.ArgumentParser(); p.add_argument("--combined", type=Path, required=True); p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
C = json.loads(a.combined.read_text())
out = {}
for variant in ("all", "exclude_flagged_neighbours"):
    rows = C[variant]["rows"]
    res = {}
    for grp in ("2016", "2017", "2018", "DES", "2023", "2024"):
        for b in "gri":
            sel = [r for r in rows if r["band"] == b and (r["epoch"] == grp or (grp == "DES" and r["epoch"] in ("2016", "2017", "2018")))]
            if not sel:
                continue
            F = np.array([r["flux"] / r["gfac"] for r in sel]); S = np.array([r["sigma"] / r["gfac"] for r in sel])
            w = 1 / S ** 2; m = float(np.sum(w * F) / np.sum(w)); s = float(1 / math.sqrt(np.sum(w)))
            chi2 = float(np.sum(((F - m) / S) ** 2))
            res[f"{grp}_{b}"] = dict(n=len(sel), F=m, sigma=s, snr=m / s, H=22.5 - 2.5 * math.log10(m) if m > 0 else None,
                                     sigma_mag=1.0857 * s / m if m > 0 else None, chi2=chi2)
    out[variant] = res
a.out.write_text(json.dumps(out, indent=1) + "\n")
for v, res in out.items():
    print("==", v)
    for k, q in res.items():
        print("  %-8s n=%2d H=%s +- %s S/N %.1f chi2 %.1f" % (k, q["n"], "%.2f" % q["H"] if q["H"] else "-", "%.2f" % q["sigma_mag"] if q["sigma_mag"] else "-", q["snr"], q["chi2"]))
