"""Fixed forced-photometry positions for P1-574 from an orbit fitted WITHOUT any DES data.

Fit: archived validation/code/refit.py (run unmodified from a copy in $WORK) on Euclid 2023 + DECam 2023 pilot
+ Subaru 2020-10-15/16/17 (baseline) + Subaru 2020-10-14 (accepted holdout) + the five H200024 positions (2019)
+ the two Codex CFHT 2017 positions (supported by both analyses; the review measured them independently to <= 0.2").
Without CFHT 2017 ("nodes_no_cfht") the 2016 along-track sigma is ~6", too large for fixed-position photometry.
Then predict position + 2x2 covariance at every DES exposure mid-time (dateobs_center) and other epochs.

usage: python3 positions.py --work $WORK/phot --kernel de440s.bsp --out results/
"""
import argparse, json, runpy, shutil, sys
from pathlib import Path
import numpy as np
from astropy.time import Time

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    src = REPO / "archive/euclid-ees/subaru"
    dst = a.work / "subaru"
    if dst.exists():
        shutil.rmtree(dst)
    for sub in ["code", "validation/code", "validation/results", "results", "des/results/joint"]:
        shutil.copytree(src / sub, dst / sub)
    data = a.work / "data"
    data.mkdir(parents=True, exist_ok=True)
    for name in ["single_phase1.json", "decam_pilot.json"]:
        shutil.copy2(REPO / "archive/euclid-ees/data" / name, data / name)

    # H200024 rows exactly as in the 2019 refit study (fit F1)
    sys.path.insert(0, str(REPO / "studies/2026-12-11-p1574-refit-2019/code"))
    import refit2019
    rows2019 = refit2019.rows_f1()
    accepted = json.loads((src / "validation/results/accepted_astrometry.json").read_text())
    sys.path.insert(0, str(dst / "validation/code"))
    import frozen
    frozen.SITES["subaru2019"] = frozen.SITES["subaru"]
    cfht2017 = [r for r in json.loads((src / "des/results/cfht/fit-joint/added.json").read_text())
                if r["site"] == "cfht" and r["utc"].startswith("2017")]
    fits = {}
    for label, added in [("nodes", accepted + rows2019 + cfht2017), ("nodes_no_cfht", accepted + rows2019), ("adopted", json.loads((src / "des/results/joint/added.json").read_text()))]:
        out = a.work / "fits" / label
        out.mkdir(parents=True, exist_ok=True)
        (out / "added.json").write_text(json.dumps(added, indent=1) + "\n")
        argv = sys.argv
        sys.argv = ["refit.py", "--kernel", str(a.kernel), "--added", str(out / "added.json"), "--out", str(out)]
        try:
            runpy.run_path(str(dst / "validation/code/refit.py"), run_name="__main__")
        finally:
            sys.argv = argv
        fits[label] = dict(fit=json.loads((out / "refit.json").read_text()),
                           state=json.loads((out / "refit_state_source.json").read_text()))

    # targets: DES exposures (review list = superset of Codex's 2016/2018 exposures) at W84
    E = json.loads((REPO / "archive/euclid-ees/review574/results/r3_des_exposures.json").read_text())["exposures"]
    E = [e for e in E if e["season"] in ("2016", "2017", "2018")]
    times = Time([e["utc"].rstrip("Z") for e in E], scale="utc")
    pred = {}
    for label, f in fits.items():
        pos, cov, _ = frozen.project(f["state"], a.kernel, times, "decam", alternatives=False)
        pred[label] = (pos, cov)
    targets = []
    for k, e in enumerate(E):
        pos, cov = pred["nodes"]
        apos, _ = pred["adopted"]
        npos, ncov = pred["nodes_no_cfht"]
        d = (apos[k] - pos[k]) * 3600 * np.array([np.cos(np.deg2rad(pos[k][1])), 1])
        targets.append(dict(exposure=e["file"].split("_ooi")[0], file=e["file"], md5=e["md5"], dq_md5=e["dq_md5"],
                            season=e["season"], band=e["band"], utc=e["utc"], ccds=e["ccds"],
                            radec_deg=pos[k].tolist(), cov_en_arcsec2=cov[k].tolist(),
                            sigma_major_arcsec=float(np.sqrt(np.linalg.eigvalsh(cov[k])[-1])),
                            adopted_minus_nodes_en_arcsec=d.tolist(),
                            no_cfht_minus_nodes_en_arcsec=((npos[k] - pos[k]) * 3600 * np.array([np.cos(np.deg2rad(pos[k][1])), 1])).tolist(),
                            no_cfht_sigma_major_arcsec=float(np.sqrt(np.linalg.eigvalsh(ncov[k])[-1]))))
    res = dict(fits={k: dict(chi2=v["fit"]["chi2"], dof=v["fit"]["dof"], elements=v["fit"]["elements"],
                             sigma=v["fit"]["element_linear_sigma"]) for k, v in fits.items()},
               fit_inputs={"nodes": "Euclid+DECam2023 (orbit.py) + Subaru 2020-10-15..17 + 2020-10-14 holdout + H200024 (5) + CFHT 2017 (2)",
                           "nodes_no_cfht": "as nodes without CFHT 2017",
                           "adopted": "archived 2016-2023 fit (includes DES 2016/2018), reproduced"},
               targets=targets)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "positions_des.json").write_text(json.dumps(res, indent=1) + "\n")
    (a.work / "nodes_state.json").write_text(json.dumps(fits["nodes"]["state"]) + "\n")
    for t in targets:
        print(t["exposure"], t["band"], "sig_major %.3f" % t["sigma_major_arcsec"], "adopted-nodes", np.round(t["adopted_minus_nodes_en_arcsec"], 3))
    print(json.dumps(res["fits"], indent=1))


if __name__ == "__main__":
    main()
