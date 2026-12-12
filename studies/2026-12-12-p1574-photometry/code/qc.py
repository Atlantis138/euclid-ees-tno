"""Post-hoc quality flags (amendment 2), applied identically to DES and reference exposures.

Q1 bright neighbour: an LS DR10 source with catalogue magnitude < 19 in the exposure's band within 6" of the
   measurement position (the PSF subtraction of such a star leaves residuals comparable to the target).
Q2 calibration failure: |median_dmag| of the faint-star check > 0.10 mag, or zero point more than 0.5 mag below
   the median zero point of the same band and epoch (cloud).
Writes results/qc.json; combine.py --qc applies it.

usage: python3 qc.py --forced results/forced_des.json results/forced_ref.json --work $WORK/phot --out results/qc.json
"""
import argparse, json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import forced as F


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--forced", type=Path, nargs="+", required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    ls = F.LSCat(a.work)
    rows = {}
    for f in a.forced:
        for k, v in json.loads(f.read_text()).items():
            c = (v["ccds"] or [{}])[0]
            if c.get("status") != "ok":
                continue
            rows[k] = (v["target"], c)
    zmed = {}
    for k, (t, c) in rows.items():
        zmed.setdefault((t["season"], t["band"]), []).append(c["zp"])
    zmed = {q: float(np.median(v)) for q, v in zmed.items()}
    out = {}
    for k, (t, c) in rows.items():
        ra, dec = t["radec_deg"]
        cat = ls.box(ra - 0.003, ra + 0.003, dec - 0.003, dec + 0.003)
        sep = np.hypot((cat["ra"] - ra) * np.cos(np.radians(dec)), cat["dec"] - dec) * 3600
        mag = 22.5 - 2.5 * np.log10(np.clip(cat[t["band"]], 1e-9, None))
        near = sep < 6.0
        bright = near & (mag < 19.0)
        sc = c.get("star_check") or {}
        dz = c["zp"] - zmed[(t["season"], t["band"])]
        q1 = bool(bright.any())
        q2 = bool((sc.get("median_dmag") is not None and abs(sc["median_dmag"]) > 0.10) or dz < -0.5)
        out[k] = dict(season=t["season"], band=t["band"], q1_bright_neighbour=q1, q2_calibration=q2,
                      brightest_within_6arcsec=(dict(sep=float(sep[near][np.argmin(mag[near])]), mag=float(mag[near].min()))
                                                if near.any() else None),
                      zp_minus_epoch_median=dz, star_check_dmag=sc.get("median_dmag"), exclude=q1 or q2)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out.items():
        if v["exclude"]:
            print(k, v)
    print("excluded", sum(v["exclude"] for v in out.values()), "of", len(out))


if __name__ == "__main__":
    main()
