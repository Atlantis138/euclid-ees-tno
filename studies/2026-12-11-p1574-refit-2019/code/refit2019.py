"""P1-574 refit with the 2019 HSC-SSP epoch (see ../PROTOCOL.md).

Runs the archived, unmodified validation/code/refit.py from a copy of archive/euclid-ees/subaru in $WORK.
Steps: setup, reproduce, f1, f2, summary.
"""
import argparse
import json
import runpy
import shutil
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
CFG = json.loads((STUDY / "config/config.json").read_text())
OUT = STUDY / "results"
H2019 = REPO / "studies/2026-12-11-p1574-h200024/results"


def save(name, obj):
    OUT.mkdir(exist_ok=True)
    (OUT / name).write_text(json.dumps(obj, indent=1) + "\n")


def copy_dir(a):
    return a.work / "subaru"


def cmd_setup(a):
    src = REPO / "archive/euclid-ees/subaru"
    dst = copy_dir(a)
    if dst.exists():
        shutil.rmtree(dst)
    for sub in ["code", "validation/code", "validation/results", "results", "des/results/joint"]:
        shutil.copytree(src / sub, dst / sub)
    # orbit.py reads Euclid/DECam inputs from <copy>/../data (archive/euclid-ees/data)
    data = a.work / "data"
    if data.exists():
        shutil.rmtree(data)
    data.mkdir(parents=True)
    for name in ["single_phase1.json", "decam_pilot.json"]:
        shutil.copy2(REPO / "archive/euclid-ees/data" / name, data / name)
    print("copied to", dst)


def run_refit(a, added_rows, label):
    """Run the archived refit.py unmodified, with the extra site label registered first."""
    d = copy_dir(a)
    out = a.work / "fits" / label
    out.mkdir(parents=True, exist_ok=True)
    (out / "added.json").write_text(json.dumps(added_rows, indent=1) + "\n")
    sys.path.insert(0, str(d / "validation/code"))
    for m in ("frozen", "orbit", "link"):
        mod = sys.modules.get(m)
        if mod is not None and not str(getattr(mod, "__file__", "")).startswith(str(d)):
            raise RuntimeError(f"module {m} already imported from {mod.__file__}")
    import frozen  # the copy's frozen.py
    frozen.SITES[CFG["site_label_2019"]] = frozen.SITES["subaru"]
    argv = sys.argv
    sys.argv = ["refit.py", "--kernel", str(a.kernel), "--added", str(out / "added.json"), "--out", str(out)]
    try:
        runpy.run_path(str(d / "validation/code/refit.py"), run_name="__main__")
    finally:
        sys.argv = argv
    return json.loads((out / "refit.json").read_text())


def archived_added(a):
    return json.loads((copy_dir(a) / "des/results/joint/added.json").read_text())


def summarize(fit):
    return dict(chi2=fit["chi2"], dof=fit["dof"], elements=fit["elements"], sigma=fit["element_linear_sigma"])


def cmd_reproduce(a):
    fit = run_refit(a, archived_added(a), "reproduce")
    arch = json.loads((REPO / CFG["archived_fit"]).read_text())
    tol = CFG["reproduction_tolerance"]
    d_chi2 = abs(fit["chi2"] - arch["chi2"])
    d_a = abs(fit["elements"]["a_au"] - arch["elements"]["a_au"])
    ok = d_chi2 <= tol["chi2_abs"] and d_a <= tol["a_au_abs"]
    res = dict(reproduced=summarize(fit), archived=summarize(arch), d_chi2=d_chi2, d_a_au=d_a, passed=bool(ok))
    print(json.dumps(res, indent=1))
    save("reproduce.json", res)


def sigma_2019(snr):
    return float(np.hypot(CFG["systematic_floor_arcsec"], CFG["fwhm_assumed_arcsec"] / (2.355 * snr)))


def rows_f1():
    tr = json.loads((H2019 / "tracklet.json").read_text())
    pix = json.loads((H2019 / "pixels.json").read_text())["visits"]
    reported = sorted((v for v in pix.values() if v["reported_in_itf"]), key=lambda v: v["expected"]["utc"])
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    def parse_sexa(ra, dec):  # same conversion as the identity pre-check's parse_sexa
        c = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
        return c.ra.deg, c.dec.deg
    rows = []
    for L, v in zip(tr["lines"], reported):
        y, mo, d = int(L[15:19]), int(L[20:22]), float(L[23:32])
        t = Time(f"{y}-{mo:02d}-{int(d):02d}", scale="utc") + (d - int(d)) * 86400 * __import__("astropy.units", fromlist=["s"]).s
        ra, dec = parse_sexa(L[32:44], L[44:56])
        rows.append(dict(site=CFG["site_label_2019"], utc=t.isot, ra_deg=float(ra), dec_deg=float(dec),
                         sigma_arcsec=sigma_2019(v["snr"]), source=f"ITF H200024 ({L[15:32].strip()})"))
    return rows


def rows_f2():
    pix = json.loads((H2019 / "pixels.json").read_text())["visits"]
    rows = []
    for k, v in sorted(pix.items()):
        e = v["expected"]
        de, dn = v["centroid_offset_en_arcsec"]
        dec = e["dec"] + dn / 3600
        ra = e["ra"] + de / 3600 / np.cos(np.deg2rad(e["dec"]))
        rows.append(dict(site=CFG["site_label_2019"], utc=e["utc"], ra_deg=float(ra), dec_deg=float(dec),
                         sigma_arcsec=sigma_2019(v["snr"]), source=f"PDR3 g visit {k} (own centroid)"))
    return rows


def evaluate(fit, rows, base):
    obs = fit["observations"][-len(rows):]
    res = []
    for r, o in zip(rows, obs):
        c = np.array(o["refit_calculated_minus_measured_en_arcsec"])
        pre = np.array(o["calculated_minus_measured_en_arcsec"])
        res.append(dict(utc=r["utc"], source=r["source"], sigma_arcsec=r["sigma_arcsec"],
                        residual_en_arcsec=c.tolist(), normalized=(c / r["sigma_arcsec"]).tolist(),
                        frozen_2020_2023_prediction_c_minus_o_arcsec=pre.tolist()))
    max_norm = max(abs(x) for r in res for x in r["normalized"])
    d_chi2 = fit["chi2"] - base["chi2"]
    arch = base
    shifts = {k: (fit["elements"][k] - arch["elements"][k]) / arch["element_linear_sigma"][k]
              for k in fit["elements"]}
    old_n = len(fit["observations"]) - len(rows)
    dres = [float(np.hypot(*(np.array(f["refit_calculated_minus_measured_en_arcsec"]) -
                             np.array(b["refit_calculated_minus_measured_en_arcsec"]))))
            for f, b in zip(fit["observations"][:old_n], base["observations"][:old_n])]
    return dict(fit=summarize(fit), rows_2019=res, max_abs_normalized=max_norm, delta_chi2=d_chi2,
                element_shift_in_archived_sigma=shifts, max_change_earlier_residuals_arcsec=max(dres))


def cmd_f1(a):
    rep = json.loads((OUT / "reproduce.json").read_text())
    if not rep["passed"]:
        raise SystemExit("reproduction failed: study incomplete")
    base = json.loads((a.work / "fits/reproduce/refit.json").read_text())
    rows = rows_f1()
    fit = run_refit(a, archived_added(a) + rows, "f1")
    ev = evaluate(fit, rows, base)
    ok_i = ev["max_abs_normalized"] < CFG["residual_limit_sigma"]
    ok_ii = ev["delta_chi2"] <= CFG["delta_chi2_limit"]["F1"]
    ev.update(criterion_i=bool(ok_i), criterion_ii=bool(ok_ii),
              verdict="2019 consistent with the 2016-2023 orbit" if ok_i and ok_ii else "tension")
    print(json.dumps({k: v for k, v in ev.items() if k != "rows_2019"}, indent=1))
    save("f1.json", ev)


def cmd_f2(a):
    base = json.loads((a.work / "fits/reproduce/refit.json").read_text())
    rows = rows_f2()
    fit = run_refit(a, archived_added(a) + rows, "f2")
    ev = evaluate(fit, rows, base)
    print(json.dumps({k: v for k, v in ev.items() if k != "rows_2019"}, indent=1))
    save("f2.json", ev)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["setup", "reproduce", "f1", "f2"])
    p.add_argument("--kernel", type=Path, default=Path("/tmp/euclid-ees-tno-work/kernels/de440s.bsp"))
    p.add_argument("--work", type=Path, default=Path("/tmp/euclid-ees-tno-work/refit2019"))
    a = p.parse_args()
    globals()["cmd_" + a.step](a)


if __name__ == "__main__":
    main()
