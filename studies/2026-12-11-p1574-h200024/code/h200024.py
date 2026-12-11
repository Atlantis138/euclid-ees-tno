"""P1-574 study of ITF tracklet H200024 (see ../PROTOCOL.md).

Steps: tracklet (A), chance (B). Uses the identity pre-check helpers and its unmodified frozen.py.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
CFG = json.loads((STUDY / "config/config.json").read_text())
sys.path.insert(0, str(REPO / CFG["precheck_code"]))
import precheck  # noqa: E402
from precheck import frozen, itf_records, offset_en  # noqa: E402

OUT = STUDY / "results"
EXPECTED_G = 25.2


def save(name, obj):
    OUT.mkdir(exist_ok=True)
    (OUT / name).write_text(json.dumps(obj, indent=1, default=float) + "\n")


def fit(mjd, ra, dec):
    """Linear motion in tangent-plane arcsec about the mean point. Returns mean pos, rate (E,N "/h), resid."""
    t0 = mjd.mean()
    ra0, dec0 = np.mean(ra), np.mean(dec)
    en = np.array([offset_en(r, d, ra0, dec0) for r, d in zip(ra, dec)])
    dt = (mjd - t0) * 24.0
    if len(mjd) < 2 or np.ptp(dt) == 0:
        return dict(t=t0, ra=ra0, dec=dec0, rate_en=[np.nan, np.nan], resid=np.zeros((len(mjd), 2)))
    A = np.stack([np.ones_like(dt), dt], axis=1)
    ce, *_ = np.linalg.lstsq(A, en[:, 0], rcond=None)
    cn, *_ = np.linalg.lstsq(A, en[:, 1], rcond=None)
    resid = en - np.stack([A @ ce, A @ cn], axis=1)
    ra_m = ra0 + ce[0] / 3600 / np.cos(np.deg2rad(dec0))
    dec_m = dec0 + cn[0] / 3600
    return dict(t=t0, ra=ra_m, dec=dec_m, rate_en=[ce[1], cn[1]], resid=resid)


def pa(rate_en):
    return float(np.rad2deg(np.arctan2(rate_en[0], rate_en[1])) % 360)


def night(itf):
    keys, codes, mjd, ra, dec, _, _ = itf_records(itf, 2019, 2019)
    keys, codes = np.array(keys), np.array(codes)
    lo, hi = CFG["night_mjd_utc"]
    m = (codes == CFG["observatory"]) & (mjd >= lo) & (mjd < hi)
    return keys[m], mjd[m], ra[m], dec[m]


def cmd_tracklet(a):
    rec = json.loads((REPO / "studies/2026-12-11-p1574-identity-precheck/results/posthoc_tracklet_H200024.json").read_text())
    lines = rec["observations"]
    mjd, ra, dec, mag = [], [], [], []
    for L in lines:
        y, mo, d = int(L[15:19]), int(L[20:22]), float(L[23:32])
        mjd.append(Time(f"{y}-{mo:02d}-{int(d):02d}", scale="utc").mjd + d - int(d))
        r, dd = precheck.parse_sexa(L[32:44], L[44:56])
        ra.append(r); dec.append(dd)
        mag.append(float(L[65:70]))
    mjd, ra, dec, mag = map(np.array, (mjd, ra, dec, mag))
    f = fit(mjd, ra, dec)
    res = np.hypot(*f["resid"].T)
    out = dict(lines=lines, mean_mjd_utc=f["t"], mean_ra=f["ra"], mean_dec=f["dec"],
               rate_arcsec_h=float(np.hypot(*f["rate_en"])), pa_deg=pa(f["rate_en"]),
               resid_en_arcsec=f["resid"].tolist(), resid_rms_arcsec=float(np.sqrt(np.mean(res ** 2))),
               resid_max_arcsec=float(res.max()), mags=mag.tolist(), mag_mean=float(mag.mean()),
               mag_sd=float(mag.std(ddof=1)), expected_g=EXPECTED_G, span_h=float(np.ptp(mjd) * 24))
    print(json.dumps({k: v for k, v in out.items() if k not in ("lines", "resid_en_arcsec")}, default=float))
    save("tracklet.json", out)


def cmd_chance(a):
    tr = json.loads((OUT / "tracklet.json").read_text())
    keys, mjd, ra, dec = night(a.itf)
    snap = json.loads((REPO / CFG["orbit_snapshot"]).read_text())
    t_mean = Time(tr["mean_mjd_utc"], format="mjd", scale="utc")
    pos, cov, rate = precheck.predict(snap, a.kernel, [t_mean.isot], "subaru")
    ref = rate[0]
    # frozen ellipse widened by 30", area
    _, semi = precheck.ellipse_ok(np.zeros(2), cov[0], CFG["ellipse_widening_arcsec"])
    ell_area_deg2 = np.pi * semi[0] * semi[1] / 3600 ** 2
    circ1_deg2 = np.pi * 1.0 / 3600 ** 2

    trk = []
    for k in np.unique(keys):
        s = keys == k
        f = fit(mjd[s], ra[s], dec[s])
        r = float(np.hypot(*f["rate_en"]))
        ok_r = abs(r - np.hypot(*ref)) <= CFG["rate_tolerance_fraction"] * np.hypot(*ref)
        dpa = abs((pa(f["rate_en"]) - pa(ref) + 180) % 360 - 180) if np.isfinite(r) else np.nan
        trk.append(dict(id=str(k), n=int(s.sum()), ra=f["ra"], dec=f["dec"], rate=r,
                        pa=pa(f["rate_en"]) if np.isfinite(r) else None,
                        motion_match=bool(np.isfinite(r) and ok_r and dpa <= CFG["pa_tolerance_deg"])))
    cx, cy = tr["mean_ra"], tr["mean_dec"]

    def sep(r1, d1):
        return np.hypot(((r1 - cx + 180) % 360 - 180) * np.cos(np.deg2rad(cy)), d1 - cy)

    cell = CFG["coverage_cell_deg"]
    rec_sep = sep(ra, dec)
    radii = {}
    for R in CFG["density_radii_deg"]:
        inside = rec_sep <= R
        cells = {(int(np.floor((r - cx) * np.cos(np.deg2rad(cy)) / cell)), int(np.floor((d - cy) / cell)))
                 for r, d in zip(ra[inside], dec[inside])}
        a_cov = len(cells) * cell ** 2
        m = [t for t in trk if t["id"] != CFG["tracklet_id"] and t["motion_match"] and sep(t["ra"], t["dec"]) <= R]
        n_all = sum(1 for t in trk if t["id"] != CFG["tracklet_id"] and sep(t["ra"], t["dec"]) <= R)
        rho = max(len(m), 1) / a_cov if a_cov > 0 else np.nan
        lam = rho * ell_area_deg2
        radii[str(R)] = dict(n_records=int(inside.sum()), n_tracklets_other=n_all, n_motion_matched=len(m),
                             matched=m, covered_area_deg2=a_cov, density_per_deg2=rho,
                             lambda_frozen_ellipse=lam, p_chance=float(1 - np.exp(-lam)),
                             lambda_1arcsec_circle=rho * circ1_deg2,
                             density_all_tracklets_per_deg2=n_all / a_cov if a_cov > 0 else np.nan)
        print(R, {k: v for k, v in radii[str(R)].items() if k != "matched"})
    ps = [v["p_chance"] for v in radii.values()]
    verdict = ("coincidence unlikely" if all(p < 0.01 for p in ps) else
               "coincidence not excluded" if any(p >= 0.05 for p in ps) else "inconclusive")
    rates = np.array([t["rate"] for t in trk if np.isfinite(t["rate"])])
    out = dict(night_records=int(len(keys)), night_tracklets=len(trk),
               night_ra_range=[float(ra.min()), float(ra.max())], night_dec_range=[float(dec.min()), float(dec.max())],
               rate_percentiles_arcsec_h=np.percentile(rates, [5, 25, 50, 75, 95]).tolist(),
               n_slow_lt_5arcsec_h=int(np.sum(rates < 5)),
               id_prefixes=sorted({t["id"][:1] for t in trk}),
               predicted=dict(ra=float(pos[0, 0]), dec=float(pos[0, 1]), rate=float(np.hypot(*ref)), pa=pa(ref)),
               ellipse_semi_axes_arcsec=semi, ellipse_area_deg2=ell_area_deg2,
               radii=radii, verdict=verdict)
    print("verdict", verdict, out["night_records"], out["night_tracklets"], out["rate_percentiles_arcsec_h"])
    save("chance.json", out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["tracklet", "chance"])
    p.add_argument("--kernel", type=Path, default=Path("/tmp/euclid-ees-tno-work/kernels/de440s.bsp"))
    p.add_argument("--itf", type=Path, default=Path("/tmp/euclid-ees-tno-work/itf/itf.txt.gz"))
    a = p.parse_args()
    globals()["cmd_" + a.step](a)


if __name__ == "__main__":
    main()
