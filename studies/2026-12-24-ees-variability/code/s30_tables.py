"""Deliverable tables: coverage, frame_flux, visit_flux, covariance, targets. Every target x exposure has exactly one status."""
import argparse
import csv
import json
import pickle
from pathlib import Path

import numpy as np
import yaml

import ees_stats as es
from ees_geom import rows

root = Path(__file__).resolve().parents[1]
f6 = lambda x: "" if x is None or (isinstance(x, float) and not np.isfinite(x)) else (f"{x:.6g}" if isinstance(x, (float, np.floating)) else x)


def reason(m, i, g):
    """Single status of a geometrically covered exposure, first failing rule in a fixed order."""
    s = str(m["status"][i])
    if s != "ok":
        return {"outside": "outside_strip", "edge": "excluded_edge", "no_patch": "excluded_no_template", "masked_core": "excluded_masked_core", "clipped_core": "excluded_clipped_core", "no_background": "excluded_no_background"}.get(s, "excluded_" + s)
    if m["ntemp"][i] < g["ntemp_min"]:
        return "excluded_no_template"
    if m["info"][i] < g["info_min"]:
        return "excluded_masked_core"
    if abs(m["stat"][i]) >= g["stat_max"]:
        return "excluded_static_source"
    if m["chi"][i] > g["chi_max"]:
        return "excluded_shape_chi2"
    return "accepted"


TXT = {"accepted": "", "excluded_edge": "closer than 8 px to the quadrant edge", "excluded_masked_core": "less than 80 % of the PSF information unmasked", "excluded_clipped_core": "core pixels rejected as outliers", "excluded_no_template": "fewer than 2 exposures of other visits for the static model",
       "excluded_static_source": "static flux under the target above 0.2 microJy", "excluded_shape_chi2": "residual chi2 of the PSF fit above 3", "excluded_no_background": "too few clean sky pixels", "outside_strip": "predicted position outside the quadrant", "not_observed_outside": "predicted position outside all quadrants of the exposure"}


def write(p, R):
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, list(dict.fromkeys(k for r in R[:2000] for k in r)), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: f6(v) for k, v in r.items()} for r in R])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=root / "results")
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    g = conf["gate"]
    T = pickle.load(open(root / "results/tests.pkl", "rb"))
    rb = {r["target"]: r for r in csv.DictReader(open(root / "results/robustness.csv"))}
    info = {r["target"]: r for r in rows("targets.csv")}
    cov = list(csv.DictReader(open(root / "results/coverage_geom.csv")))
    meas = {}
    CO, FR, VI, CV, npz = [], [], [], [], {}
    for n in info:
        p = a.work / "targets" / f"{n}.pkl"
        if p.exists():
            R = pickle.load(open(p, "rb"))
            v = es.visits(R["main"], g)
            meas[n] = (R, v, {k: i for i, k in enumerate(R["main"]["keys"])})
            m = R["main"]
            npz[n] = m["cov"][np.ix_(v["ok"], v["ok"])]
            npz[n + "_keys"] = np.array([m["keys"][i] for i in v["ok"]])
            det = set(info[n]["phase1_detected_visits"].split("|"))
            for j, vv in enumerate(v["visit"]):
                VI.append(dict(target=n, batch=info[n]["batch"], role=info[n]["role"], visit=vv, mid_mjd_utc=f"{v['t'][j]:.9f}", n_exposures=int(v["n"][j]), flux_uJy=v["f"][j], sigma_uJy=v["C"][j, j]**0.5, chi2_within=v["chi_in"][j], phase1_detected=int(vv in det)))
                for k in range(j, len(v["visit"])):
                    CV.append(dict(target=n, visit_i=vv, visit_j=v["visit"][k], cov_uJy2=v["C"][j, k]))
    for r in cov:
        n, k = r["target"], f"{r['visit']}_{r['dither']}"
        b = dict(target=n, batch=r["batch"], role=r["role"], visit=r["visit"], dither=r["dither"], vis_file=r["vis_file"], mid_mjd_utc=r["mid_mjd_utc"])
        if n not in meas:
            st = "not_processed"
        elif k in meas[n][2]:
            st = reason(meas[n][0]["main"], meas[n][2][k], g)
        else:
            st = "not_observed_outside" if r["quad"] in ("0", "") else "outside_strip"
        if st == "accepted":
            assert meas[n][2][k] in meas[n][1]["ok"]
        CO.append({**b, "quadrant": r["quad"], "x0": r["x0"], "y0": r["y0"], "edge_px": r["edge_px"], "geometry": r["geom_status"], "status": st, "reason": TXT.get(st, ""), "reported_exposure": r["reported_exposure"], "reported_visit": r["reported_visit"], "phase1_visit": r["phase1_visit"], "in_supplied_plan": r["in_plan"],
                   "ra_deg": r["ra_deg"], "dec_deg": r["dec_deg"], "sig_ra_mas": r["sig_ra_mas"], "sig_dec_mas": r["sig_dec_mas"]})
        if n in meas and k in meas[n][2]:
            R, v, ix = meas[n]
            i, m = ix[k], R["main"]
            lv = R["lovo"].get(r["visit"])
            fl = lv["flux"][list(lv["idx"]).index(i)] if lv is not None and i in lv["idx"] else np.nan
            ap_ = R["aper"]
            FR.append({**b, "quadrant": int(m["quad"][i]), "x": m["x"][i], "y": m["y"][i], "status": st, "flux_uJy": float(m["flux"][i]), "sigma_uJy": float(m["var"][i])**0.5 if np.isfinite(m["var"][i]) else np.nan, "sky_adu": float(m["sky"][i]), "sky_rms_adu": float(m["skyrms"][i]), "uJy_per_adu": float(m["scale"][i]),
                       "static_uJy": float(m["stat"][i]), "static_sigma_uJy": float(m["estat"][i]), "shape_chi2": float(m["chi"][i]), "psf_info": float(m["info"][i]), "flg_or_core": int(m["flags"][i]), "n_masked_core": int(m["nmask"][i]), "n_template_exposures": int(m["ntemp"][i]), "reported_exposure": r["reported_exposure"],
                       "flux_aperture_uJy": float(ap_["flux"][i]), "sigma_aperture_uJy": float(ap_["var"][i])**0.5 if np.isfinite(ap_["var"][i]) else np.nan, "flux_track_without_visit_uJy": float(fl), "flux_constant_velocity_uJy": float(R["cv"]["flux"][i])})
    write(a.out / "coverage.csv", CO)
    write(a.out / "frame_flux.csv", FR)
    write(a.out / "visit_flux.csv", VI)
    write(a.out / "covariance.csv", CV)
    np.savez_compressed(a.out / "covariance_exposure.npz", **npz)
    TT = []
    rp = root / "results/recentre.csv"                     # added after the results were seen; does not change the frozen class
    pos = {r["target"]: r for r in csv.DictReader(open(rp))} if rp.exists() else {}
    for n, r in info.items():
        t, o = T["R"].get(n), rb.get(n, {})
        d = dict(target=n, batch=r["batch"], role=r["role"], phase1_status=r["phase1_status"], exposures_planned=sum(1 for c in CO if c["target"] == n), exposures_accepted=0, visits_accepted=0)
        if n in meas:
            v = meas[n][1]
            k = len(v["f"])
            d.update(exposures_accepted=len(v["ok"]), visits_accepted=k)
            if k:
                d["span_h"] = float(np.ptp(v["t"]) * 24)
            if k >= 2:
                Q, mu, s, dof = es.constant_fit(v)
                d.update(mean_flux_uJy=mu, mean_sigma_uJy=s, vis_mag=float(23.9 - 2.5 * np.log10(mu)) if mu > 0 else np.nan, Q=Q, dof=dof)
        d["result"] = "NA"
        if t:
            ok = t["status"] == "tested"
            fam = r["role"] in ("PRIMARY", "EXTENSION")
            d.update(p=t["p"] if ok else "NA", p_in_family=t["p"] if fam else "", p_bh=t.get("p_bh", ""), p_by=t.get("p_by", ""), p_chi2_nominal=t.get("p_chi2", ""), p_selection_ge3=t.get("p_ge3", ""), p_selection_pattern=t.get("p_pattern", ""))
        for k in ("contrast", "D", "z", "lag_h", "dm_lo95", "dm_lo68", "dm_med", "dm_hi68", "dm_hi95", "R1_p_lovo", "R2_p_aper", "R2_same_sign", "R3_p_drop1", "R4_ratio", "R5_p_cv", "R1_pass", "R2_pass", "R3_pass", "R4_pass", "R5_pass", "R6_pass"):
            d[k] = o.get(k, "")
        c = o.get("class")
        q = pos.get(n, {})
        d["p_recentred"], d["max_position_offset_mas"], d["max_offset_visit"] = q.get("p_recentred", ""), q.get("max_offset_mas", ""), q.get("max_offset_visit", "")
        d["position_check"] = "" if not q or c in (None, "not detected") or r["role"] not in ("PRIMARY", "EXTENSION") else "holds" if float(q["p_recentred"]) < 0.01 else "fails" if float(q["p_recentred"]) > 0.05 else "weakened"
        if r["role"] == "CASE":
            d["result"], d["reason"] = "case study", "see results/p1417 and the P1-417 page"
        elif r["role"] == "PILOT":
            d["result"], d["reason"] = "pilot", "used in development; outside every test family"
        elif n not in meas:
            d["result"], d["reason"] = "not processed", "no measurement"
        elif not t or t["status"] != "tested":
            d["result"], d["reason"] = "insufficient data", f"{d['visits_accepted']} accepted visits; at least 3 needed"
        else:
            d["result"] = c
            fl = [q for q in ("R1", "R2", "R3", "R4", "R5", "R6") if o.get(f"{q}_pass") in ("0", "")]
            d["reason"] = {"not detected": "corrected p above 0.05", "robust variation": "passes R1-R6"}.get(c, "fails or lacks " + ",".join(fl))
        TT.append(d)
    write(a.out / "targets.csv", TT)
    write(a.out / "candidates.csv", [d for d in TT if d["result"] in ("robust variation", "needs review", "contaminated")] or [dict(target="", note="no object passes the corrected threshold")])
    from collections import Counter
    S = dict(targets=len(TT), exposures=len(CO), status=dict(Counter(c["status"] for c in CO)), results={f: dict(Counter(d["result"] for d in TT if d["role"] == f)) for f in ("PRIMARY", "EXTENSION", "PILOT", "CASE")},
             visits=len(VI), accepted=sum(c["status"] == "accepted" for c in CO), accepted_unreported_exposure=sum(c["status"] == "accepted" and c["reported_exposure"] == "0" for c in CO), accepted_unreported_visit=sum(c["status"] == "accepted" and c["reported_visit"] == "0" for c in CO))
    S["position_check"] = {k: dict(Counter(d["position_check"] for d in TT if d["result"] == k)) for k in ("robust variation", "needs review", "contaminated")}
    json.dump(S, open(a.out / "table_summary.json", "w"), indent=1)
    print(json.dumps(S, indent=1))


if __name__ == "__main__":
    main()
