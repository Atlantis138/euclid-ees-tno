"""Independent coverage from the real quadrant headers and refitted motion. No pixels, no magnitudes.

Every target x long exposure within the arc +- 1.1 d is located in all 144 quadrants.
Output: results/coverage_geom.csv, WORK/tracks.json
"""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ees_geom import NX, NY, Frames, Observer, Track, mjd, rows

FLOOR = 0.005     # arcsec, added in quadrature to each reported coordinate error


def reported(target_rows):
    t, ra, dec, cov = [], [], [], []
    for r in target_rows:
        a, b, c = float(r["rmsRA_as"]), float(r["rmsDec_as"]), float(r["rmsCorr"] or 0)
        t.append(mjd(r["utc"])), ra.append(float(r["ra_deg"])), dec.append(float(r["dec_deg"]))
        cov.append(np.array([[a * a + FLOOR**2, a * b * c], [a * b * c, b * b + FLOOR**2]]))
    return np.array(t), np.array(ra), np.array(dec), cov


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    F = Frames(a.work)
    assert len(F.rec) == 593
    O = Observer(F)
    pos = defaultdict(list)
    for r in rows("positions.csv"):
        pos[r["target"]].append(r)
    plan = {(r["target"], r["visit"], int(r["dither"])): r for r in rows("plan.csv")}
    T = rows("targets.csv")
    out, seen, tj = [], set(), {}
    for tr in T:
        n = tr["target"]
        t, ra, dec, cov = reported(pos[n])
        trk = Track(O, t, ra, dec, cov)
        rep = {(r["visit"], int(d)): r for r in pos[n] for d in r["dithers"]}
        repv = {r["visit"] for r in pos[n]}
        old = set(tr["phase1_detected_visits"].split("|"))
        tj[n] = dict(chi2=round(trk.chi2, 2), dof=trk.dof, npos=trk.npos, rate=[round(v, 5) for v in trk.rate],
                     gamma=round(float(trk.par[4]), 5), sgamma=round(float(trk.cov[4, 4]**.5), 5))
        for k in F.keys:
            tm = F.mid[k]
            if not (t.min() - 1.1 < tm < t.max() + 1.1):
                continue
            pr, pd, pc = trk.predict(tm)
            loc = F.locate(k, pr, pd, margin=12)
            p = plan.get((n, k[0], k[1]))
            if not loc:
                if p is not None:
                    seen.add((n, *k))
                    out.append([n, tr["batch"], tr["role"], *k, f"{tm:.9f}", f"{pr:.8f}", f"{pd:.8f}", *[f"{v*1000:.1f}" for v in (pc[0, 0]**.5, pc[1, 1]**.5)],
                                0, "", "", "", "outside_all_quadrants", int(k in rep), int(k[0] in repv), int(k[0] in old), 1, f"{max(0, t.min()-tm, tm-t.max())*24:.3f}", F.rec[k]["file"]])
                continue
            q, x, y, e = loc[0]
            st = "inside" if e >= 8 else ("edge" if e >= 0 else "just_outside")
            seen.add((n, *k))
            out.append([n, tr["batch"], tr["role"], *k, f"{tm:.9f}", f"{pr:.8f}", f"{pd:.8f}", *[f"{v*1000:.1f}" for v in (pc[0, 0]**.5, pc[1, 1]**.5)],
                        q, f"{x:.2f}", f"{y:.2f}", f"{e:.2f}", st, int(k in rep), int(k[0] in repv), int(k[0] in old), int(p is not None),
                        f"{max(0, t.min()-tm, tm-t.max())*24:.3f}", F.rec[k]["file"]])
    a.out.mkdir(exist_ok=True, parents=True)
    hdr = ("target batch role visit dither mid_mjd_utc ra_deg dec_deg sig_ra_mas sig_dec_mas quad x0 y0 edge_px geom_status "
           "reported_exposure reported_visit phase1_visit in_plan extrap_h vis_file").split()
    with open(a.out / "coverage_geom.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(hdr)
        w.writerows(out)
    json.dump(tj, open(a.work / "tracks.json", "w"), indent=0)
    miss = set(plan) - seen
    print("rows", len(out), "status", Counter(r[14] for r in out))
    print("in plan", sum(r[18] for r in out), "of", len(plan), "missing from this list", len(miss))
    print("inside but not in plan", sum(1 for r in out if r[14] == "inside" and not r[18]))
    print("reported exposures", sum(r[15] for r in out), "by status", Counter(r[14] for r in out if r[15]))
    ins = [r for r in out if r[14] == "inside"]
    print("inside: reported", sum(r[15] for r in ins), "unreported exposure in reported visit", sum(1 for r in ins if not r[15] and r[16]),
          "in unreported visit", sum(1 for r in ins if not r[16]))
    print("object-visits inside", len({(r[0], r[3]) for r in ins}), "unreported visits", len({(r[0], r[3]) for r in ins if not r[16]}))
    print("tracks chi2/dof", sum(v["chi2"] for v in tj.values()) / sum(v["dof"] for v in tj.values()))


if __name__ == "__main__":
    main()
