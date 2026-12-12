"""Apply the frozen assessment rules of PLAN.md / config.json to results/combined_hsc.json.

1. Method consistency (2020-10-14, -15): paired per-visit differences A - B (same visits, same calibration);
   |mean| > 2 sigma_mean flags static contamination and method B replaces A for that night.
2. Primary H_Sub: all-night weighted mean (prior colour), using the method chosen per night by rule 1.
3. z_DES against the DES study's H_r; archived Subaru reproduction check on 2020-10-14 (|dH| < 0.15 mag).

usage: python3 hsc_assess.py --config config/config.json --combined results/combined_hsc.json --out results/assessment_hsc.json
"""
import argparse, json, math
from pathlib import Path

import numpy as np


def allnights(nights):
    F = np.array([10 ** (-0.4 * (x["H_r"] - 22.5)) for x in nights.values()])
    S = np.array([x["sigma_mag"] / 1.0857 * f for x, f in zip(nights.values(), F)])
    w = 1 / S ** 2
    Fm = np.sum(w * F) / np.sum(w)
    return dict(H_r=float(22.5 - 2.5 * math.log10(Fm)), sigma_mag=float(1.0857 / Fm / math.sqrt(np.sum(w))),
                chi2_nights=float(np.sum(w * (F - Fm) ** 2)), n_nights=len(F),
                nights={k: (x["H_r"], x["sigma_mag"]) for k, x in nights.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--combined", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())["assessment"]
    C = json.loads(a.combined.read_text())
    res = dict(rules=cfg["rules"], variants={})
    for cname in C["config"]["target_colours"]:
        A = C["variants"][f"{cname}_methodA"]["nights"]
        B = C["variants"][f"{cname}_methodB"]["nights"]
        consistency, chosen = {}, {}
        for n in A:
            if n in B:
                fa = {r["visit"]: r["f"] for r in A[n]["per_visit"]}
                fb = {r["visit"]: r["f"] for r in B[n]["per_visit"]}
                common = sorted(set(fa) & set(fb))
                d = np.array([fa[v] - fb[v] for v in common])
                mean, sem = float(d.mean()), float(d.std(ddof=1) / math.sqrt(len(d)))
                flag = abs(mean) > 2 * sem
                consistency[n] = dict(n=len(d), mean_A_minus_B_nmgy=mean, sem=sem, z=mean / sem,
                                      dH_A_minus_B=A[n]["H_r"] - B[n]["H_r"], flagged=bool(flag))
                chosen[n] = "B" if flag else "A"
            else:
                chosen[n] = "A"
        nights = {n: (B[n] if chosen[n] == "B" else A[n]) for n in A}
        H = allnights(nights)
        HA = allnights(A)
        des = cfg["des_reference"]
        z = (des["H_r"] - H["H_r"]) / math.sqrt(des["sigma"] ** 2 + H["sigma_mag"] ** 2 + cfg["rotation_allowance_mag"] ** 2)
        verdict = ("resolved" if abs(z) <= 2 else "unresolved tension" if abs(z) <= 3 else
                   "significant tension (DES brighter)" if z < 0 else "significant tension (DES fainter)")
        n14 = nights["03209"]
        arch = cfg["archived_subaru"]
        res["variants"][cname] = dict(
            method_consistency=consistency, method_per_night=chosen, H_sub_all_nights=H, H_sub_all_nights_methodA_only=HA,
            z_DES=z, verdict_DES=verdict,
            archived_check=dict(H_new_2020_10_14=n14["H_r"], sigma=n14["sigma_mag"], H_archived=arch["H_r"],
                                dH_new_minus_archived=n14["H_r"] - arch["H_r"],
                                reproduced=bool(abs(n14["H_r"] - arch["H_r"]) < 0.15)))
        print(cname, "methods", chosen, {k: round(v["z"], 2) for k, v in consistency.items()},
              "H_Sub %.3f +- %.3f" % (H["H_r"], H["sigma_mag"]), "z_DES %.2f" % z, verdict,
              "| 10-14 %.3f vs archived %.2f" % (n14["H_r"], arch["H_r"]))
    res["primary"] = "prior"
    a.out.write_text(json.dumps(res, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
