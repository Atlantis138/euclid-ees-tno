"""Compare the frozen mover catalogue with the Euclid DET + DECam bound-orbit family (run only after the freeze commit).

Uses the archived subaru/code/orbit.py from a copy in $WORK. Steps: setup, run.
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
CFG = json.loads((STUDY / "config/config.json").read_text())
OUT = STUDY / "results"


def cmd_setup(a):
    src = REPO / "archive/euclid-ees/subaru"
    dst = a.work / "subaru"
    if dst.exists():
        shutil.rmtree(dst)
    for sub in ["code", "results/horizons"]:
        shutil.copytree(src / sub, dst / sub)
    data = a.work / "data"
    data.mkdir(parents=True, exist_ok=True)
    for name in ["single_phase1.json", "decam_pilot.json"]:
        shutil.copy2(REPO / "archive/euclid-ees/data" / name, data / name)


def cmd_run(a):
    sys.path.insert(0, str(a.work / "subaru/code"))
    from astropy.coordinates import solar_system_ephemeris
    from astropy.time import Time
    from orbit import model, propagate, prepare_dynamics
    E = CFG["euclid_comparison"]
    links = [l for l in json.loads((OUT / f"links_{a.mode}.json").read_text()) if l["in_catalogue_region"]]
    epochs = sorted({t["t_jd"] for l in links for t in l["tracklets"]})
    eps = np.r_[epochs, np.array(epochs) - 1 / 48, np.array(epochs) + 1 / 48]
    with solar_system_ephemeris.set(str(a.kernel)):
        rv = np.arange(-0.004, 0.00401, 0.00001)
        records, state, meta = model("P1-574", False, "2023-12-31T01:33:00", a.work / "subaru/results/horizons", rv_grid=rv)
        rng = np.random.default_rng(E["draw_seed"])
        S, node = [], []
        for k, (v, p, cov, st, chi, ainv, res) in enumerate(records):
            S.append(st)
            node.append(k)
            for d in rng.multivariate_normal(p, cov, size=E["draws_per_node"]):
                S.append(np.concatenate(state(d, v)))
                node.append(k)
        S, node = np.array(S), np.array(node)
        dates = Time(eps, format="jd", scale="utc")
        pos = propagate(S, meta["t0_tdb"], dates, dynamics=prepare_dynamics(meta["t0_tdb"], dates))  # (n_states, n_dates, 2)
    ne = len(epochs)
    idx = {t: i for i, t in enumerate(epochs)}
    out = []
    for l in links:
        per_node = []
        for k in range(len(records)):
            sel = node == k
            worst, rates = 0., []
            for t in l["tracklets"]:
                i = idx[t["t_jd"]]
                cosd = np.cos(np.deg2rad(t["dec"]))
                dE = (pos[sel, i, 0] - t["ra"]) * 3600 * cosd
                dN = (pos[sel, i, 1] - t["dec"]) * 3600
                worst = max(worst, float(np.hypot(dE, dN).min()))
            # rate: positional velocity between the outer linked nights vs the family nominal over the same interval
            a_, b_ = l["tracklets"][0], l["tracklets"][-1]
            dt = (b_["t_jd"] - a_["t_jd"]) * 24
            cosd = np.cos(np.deg2rad(a_["dec"]))
            v_obs = np.array([(b_["ra"] - a_["ra"]) * 3600 * cosd, (b_["dec"] - a_["dec"]) * 3600]) / dt
            nom = np.flatnonzero(sel)[0]
            pa, pb = pos[nom, idx[a_["t_jd"]]], pos[nom, idx[b_["t_jd"]]]
            v_fam = np.array([(pb[0] - pa[0]) * 3600 * cosd, (pb[1] - pa[1]) * 3600]) / dt
            per_node.append((worst, float(np.hypot(*(v_obs - v_fam))), float(records[k][0])))
        per_node = np.array(per_node)
        okk = (per_node[:, 0] <= E["pos_tol_arcsec_max"]) & (per_node[:, 1] <= E["rate_tol_arcsec_per_h"])
        best = int(np.argmin(per_node[:, 0]))
        out.append(dict(nights=l["nights"], joint_snr=l["joint_snr"], ref_radec=l["ref_radec"],
                        mags=[t["mag"] for t in l["tracklets"]],
                        compatible=bool(okk.any()), n_compatible_nodes=int(okk.sum()),
                        best_node_rv=per_node[best, 2], best_max_offset_arcsec=per_node[best, 0],
                        best_rate_diff_arcsec_per_h=per_node[best, 1],
                        min_rate_diff_arcsec_per_h=float(per_node[:, 1].min())))
    res = dict(n_movers_in_region=len(links), n_bound_nodes=len(records), draws_per_node=E["draws_per_node"],
               n_compatible=sum(o["compatible"] for o in out),
               outcome={0: "not recovered", 1: "unique"}.get(sum(o["compatible"] for o in out), "ambiguous"),
               movers=out)
    (OUT / ("euclid_comparison.json" if a.mode == "real" else f"euclid_comparison_{a.mode}.json")).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "movers"}, indent=1))
    for o in out:
        if o["compatible"] or o["best_max_offset_arcsec"] < 5:
            print(json.dumps(o))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["setup", "run"])
    p.add_argument("--kernel", type=Path, default=Path("/tmp/euclid-ees-tno-work/kernels/de440s.bsp"))
    p.add_argument("--mode", default="real", choices=["real", "scramble"], help="scramble: post-hoc control")
    p.add_argument("--work", type=Path, default=Path("/tmp/euclid-ees-tno-work/blind2020-compare"))
    a = p.parse_args()
    globals()["cmd_" + a.step](a)


if __name__ == "__main__":
    main()
