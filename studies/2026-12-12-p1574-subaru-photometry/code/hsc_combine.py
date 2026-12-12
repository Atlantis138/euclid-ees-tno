"""Calibrate the HSC r2 forced photometry to DECam r (Legacy Surveys DR10) and compute reduced magnitudes.

Per night: pooled LS DR10 point sources give, by robust least squares,
    r_LS = inst + zp_visit + c_night * ((g-r)_LS - pivot)      (inst = -2.5 log10 counts)
The target's DECam-r-equivalent flux (nmgy) for colour (g-r)_t is
    f = (counts - blank_median) / inject_ratio * 10^(-0.4 (zp_visit + c_night ((g-r)_t - pivot) - 22.5)).
Errors: blank sigma per visit (statistical); per night, a zero-point systematic shared by all visits of the night
(robust scatter of per-star mean residuals / sqrt(N stars)) and the colour-term uncertainty times the target-colour
uncertainty. Reduced magnitude: H_r = m - 5 log10(r Delta) - beta alpha (geometry from the DES study's combine.py).

usage: python3 hsc_combine.py --config config/config.json --forced results/forced_hsc.json \
           --state $WORK/phot/nodes_state.json --kernel de440s.bsp --out results/combined_hsc.json
"""
import argparse, json, math, sys
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "2026-12-12-p1574-photometry" / "code"))
from combine import geometry  # noqa: E402


def calibrate(visits, pivot, clip=3.0):
    rows = []
    for j, v in enumerate(visits):
        s = v.get("stars")
        if v.get("status") != "ok" or not s:
            continue
        for k in range(len(s["r"])):
            rows.append((j, s["r"][k], s["gr"][k], -2.5 * math.log10(s["counts"][k]), round(s["ra"][k], 5), round(s["dec"][k], 5)))
    a = np.array(rows, dtype=object)
    J = a[:, 0].astype(int); R = a[:, 1].astype(float); GR = a[:, 2].astype(float); INST = a[:, 3].astype(float)
    star = np.array([f"{x}_{y}" for x, y in zip(a[:, 4], a[:, 5])])
    vis = sorted(set(J))
    keep = np.ones(len(R), bool)
    for _ in range(8):
        A = np.zeros((len(R), len(vis) + 1))
        for q, j in enumerate(vis):
            A[J == j, q] = 1
        A[:, -1] = GR - pivot
        coef, *_ = np.linalg.lstsq(A[keep], (R - INST)[keep], rcond=None)
        res = (R - INST) - A @ coef
        s = 1.4826 * np.median(np.abs(res[keep]))
        new = np.abs(res) < clip * max(s, 0.01)
        if (new == keep).all():
            break
        keep = new
    # colour-term uncertainty from the residual scatter
    cov = np.linalg.pinv(A[keep].T @ A[keep]) * np.var(res[keep])
    per_star = {}
    for st, rr, k in zip(star, res, keep):
        if k:
            per_star.setdefault(st, []).append(rr)
    means = np.array([np.mean(v) for v in per_star.values()])
    zp_sys = 1.4826 * np.median(np.abs(means - np.median(means))) / math.sqrt(len(means))
    zp = {vis[q]: float(coef[q]) for q in range(len(vis))}
    return dict(zp=zp, c=float(coef[-1]), c_err=float(math.sqrt(cov[-1, -1])), n_stars=int(len(means)),
                n_measurements=int(keep.sum()), rms=float(np.std(res[keep])), zp_sys=float(zp_sys),
                star_mean_residual_scatter=float(1.4826 * np.median(np.abs(means - np.median(means)))))


def night_flux(visits, cal, method, gr, pivot):
    out = []
    for j, v in enumerate(visits):
        if v.get("status") != "ok" or j not in cal["zp"]:
            continue
        key, bkey, skey = ("flux_counts_A", "blank_median_counts", "sigma_counts") if method == "A" else \
                          ("flux_counts_B", "blank_median_counts_B", "sigma_counts_B")
        if key not in v or not np.isfinite(v.get(key, np.nan)):
            continue
        ratio = v["inject_ratio_offset"]
        scale = 10 ** (-0.4 * (cal["zp"][j] + cal["c"] * (gr - pivot) - 22.5))
        out.append(dict(visit=v["visit"], utc=v["utc"], f=(v[key] - v[bkey]) / ratio * scale, s=v[skey] / ratio * scale))
    return out


def wmean(rows):
    f = np.array([r["f"] for r in rows]); s = np.array([r["s"] for r in rows])
    w = 1 / s ** 2
    F = float(np.sum(w * f) / np.sum(w)); S = float(1 / math.sqrt(np.sum(w)))
    chi2 = float(np.sum(w * (f - F) ** 2))
    return F, S, chi2, len(f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--forced", type=Path, required=True)
    p.add_argument("--state", type=Path, required=True)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())["combine"]
    st = json.loads(a.state.read_text())
    D = json.loads(a.forced.read_text())
    pivot, beta = cfg["colour_pivot_gr"], cfg["beta"]
    res = dict(config=cfg, nights={}, variants={})
    for night, v in sorted(D.items()):
        cal = calibrate(v["visits"], pivot)
        res["nights"][night] = dict(calibration={k: x for k, x in cal.items() if k != "zp"},
                                    zp_visit={str(v["visits"][j]["visit"]): z for j, z in cal["zp"].items()})
    for cname, (gr, grs) in cfg["target_colours"].items():
        for method in ("A", "B"):
            nights = {}
            for night, v in sorted(D.items()):
                cal = calibrate(v["visits"], pivot)
                rows = night_flux(v["visits"], cal, method, gr, pivot)
                if len(rows) < 2:
                    continue
                F, S, chi2, n = wmean(rows)
                sys_mag = math.hypot(cal["zp_sys"], cal["c_err"] * abs(gr - pivot), abs(cal["c"]) * grs)
                Stot = math.hypot(S, 0.921 * abs(F) * sys_mag)
                tmid = Time(np.mean([Time(r["utc"]).mjd for r in rows]), format="mjd", scale="utc")
                (r, Dl, al), = geometry(st["state"], st["t0_tdb"], [tmid], a.kernel)
                g = 5 * math.log10(r * Dl) + beta * al
                m = 22.5 - 2.5 * math.log10(F) if F > 0 else None
                nights[night] = dict(F_nmgy=F, sigma_stat=S, sigma_total=Stot, snr=F / S, chi2=chi2, n=n,
                                     mag_r=m, sigma_mag=1.0857 * Stot / F if F > 0 else None, utc_mid=tmid.isot,
                                     r_au=r, delta_au=Dl, alpha_deg=al, geom=g, H_r=(m - g) if m else None,
                                     zp_sys_mag=sys_mag, per_visit=rows)
            # all nights: weighted mean of reduced-magnitude fluxes, night systematics treated as independent
            fr = [(10 ** (-0.4 * (x["H_r"] - 22.5)), x["sigma_mag"] / 1.0857 * 10 ** (-0.4 * (x["H_r"] - 22.5)))
                  for x in nights.values() if x["H_r"] is not None]
            Fh = np.array([q[0] for q in fr]); Sh = np.array([q[1] for q in fr]); w = 1 / Sh ** 2
            FH = float(np.sum(w * Fh) / np.sum(w)); SH = float(1 / math.sqrt(np.sum(w)))
            res["variants"][f"{cname}_method{method}"] = dict(
                nights=nights, all_nights=dict(H_r=22.5 - 2.5 * math.log10(FH), sigma_mag=1.0857 * SH / FH,
                                               chi2_nights=float(np.sum(w * (Fh - FH) ** 2)), n_nights=len(Fh)))
            print(cname, method, {k: "%.2f+-%.2f (S/N %.1f, n %d, chi2 %.1f)" % (x["H_r"], x["sigma_mag"], x["snr"], x["n"], x["chi2"])
                                  for k, x in nights.items() if x["H_r"]},
                  "ALL %.3f +- %.3f" % (res["variants"][f"{cname}_method{method}"]["all_nights"]["H_r"],
                                        res["variants"][f"{cname}_method{method}"]["all_nights"]["sigma_mag"]))
    a.out.write_text(json.dumps(res, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
