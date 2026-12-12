"""Diagnostics for the Subaru 2020 forced photometry (D1-D3 of PLAN.md; the control-star test is post hoc).

D1  header calibration: aperture fluxes (radius 2.5") of the same compact sources in the cached Codex warps
    (zero point 27.0 from FLUXMAG0; hscla-cache group oct14-only) and in the LS-calibrated CORR frames of the
    same visits (zp_visit from hsc_combine, colour pivot g-r = 0.9).
D2  Gaussian-model flux: Codex's estimator (free-width Gaussian + constant within r < 2", on a weighted stack of
    stamps resampled to a 0.2" sky grid) applied to LS point sources on the CORR frames of 2020-10-14, against
    their LS catalogue flux converted to r2 with the night's colour term; also single-visit PSF and Gaussian
    seeing (FWHM) per visit.
D3  control light curves (post hoc): LS point sources of r = 23-24.5 measured at fixed positions in every visit
    of a night with method A; chi^2/dof about their weighted mean, with the same blank sigma as the target.

usage: python3 hsc_diag.py --config config/config.json --forced results/forced_hsc.json --combined results/combined_hsc.json \
           --index results/hscla_index.json --phot $WORK/phot --pixels $WORK/hscla/corr \
           --warps $WORK/hsc/p1574holdout/oct14-only/core03 --out results/diagnostics_hsc.json
"""
import argparse, json, math, sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hsc_forced  # noqa: E402
from hsc_forced import HSCCCD, PIX, forced  # noqa: E402

OFF = np.round(np.arange(-4.0, 4.0001, 0.2), 3)
GX, GY = np.meshgrid(OFF, OFF)


def gauss_fit(im, w, xy=GX, yx=GY, rmax=2.0, scale=0.2):
    m = np.isfinite(im) & (xy ** 2 + yx ** 2 < rmax ** 2) & (w > 0)
    def res(p):
        x, y, amp, base, width = p
        return (amp * np.exp(-((xy[m] - x) ** 2 + (yx[m] - y) ** 2) / (2 * width ** 2)) + base - im[m]) * np.sqrt(w[m])
    c = im.shape[0] // 2
    r = least_squares(res, [0, 0, max(1e-6, im[c, c]), 0, 0.4], bounds=([-1.1, -1.1, 0, -np.inf, .28], [1.1, 1.1, np.inf, np.inf, 1.2]))
    x, y, amp, base, width = r.x
    return float(2 * np.pi * amp * width ** 2 / scale ** 2), float(width * 2.355)


def stamp(c, ra, dec, scale_nmgy):
    """Background-subtracted image resampled on the 0.2" sky grid around (ra, dec), in nmgy per 0.2" pixel."""
    cd = np.cos(np.radians(dec))
    x, y = c.sky2pix(ra + GX / 3600 / cd, dec + GY / 3600)
    img = np.where(c.bad, np.nan, c.img)
    s = map_coordinates(img, [y, x], order=1, cval=np.nan, prefilter=False)
    return s * scale_nmgy * (0.2 / PIX) ** 2


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("config", "forced", "combined", "index", "phot", "pixels", "warps", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())["forced"]
    F = json.loads(a.forced.read_text())
    C = json.loads(a.combined.read_text())
    idx = {r["visit"]: r for r in json.loads(a.index.read_text())["visits"] if r["hits"]}
    lscat = forced.LSCat(a.phot)
    out = {}
    pivot = C["config"]["colour_pivot_gr"]
    for night, nd in sorted(F.items()):
        cal = C["nights"][night]
        cterm = cal["calibration"]["c"]
        zpv = {int(k): v for k, v in cal["zp_visit"].items()}
        ok = [v for v in nd["visits"] if v.get("status") == "ok" and v["visit"] in zpv]
        ccds, mids = [], []
        for v in ok:
            r = idx[v["visit"]]
            path = a.pixels / f"CORR-{v['visit']:07d}-{r['hits'][0]['ccd']}.fits"
            t = Time(v["utc"], scale="utc")
            ccds.append(HSCCCD(path, t.decimalyear, cfg, lscat, a.phot))
            mids.append(t)
        c0 = ccds[0]
        cat = c0.cat
        rmag = 22.5 - 2.5 * np.log10(np.clip(cat["r"], 1e-9, None))
        gmag = 22.5 - 2.5 * np.log10(np.clip(cat["g"], 1e-9, None))
        # ---------------- D3 controls
        sel = np.flatnonzero(cat["psf"] & (rmag > 23.0) & (rmag < 24.5) & (cat["mask"] == 0))
        ctrl = []
        for k in sel:
            fl, sg, vl = [], [], []
            for v, c in zip(ok, ccds):
                x, y = c.sky2pix(cat["ra"][k], cat["dec"][k])
                f = c.fit_flux(float(x), float(y), cfg)
                if not np.isfinite(f):
                    continue
                sc = 10 ** (-0.4 * (zpv[v["visit"]] - 22.5))
                fl.append((f - v["blank_median_counts"]) * sc)
                sg.append(v["sigma_counts"] * sc)
                vl.append(v["visit"])
            if len(fl) < max(5, 0.8 * len(ok)):
                continue
            fl, sg = np.array(fl), np.array(sg)
            w = 1 / sg ** 2
            m = np.sum(w * fl) / np.sum(w)
            ctrl.append(dict(r=float(rmag[k]), n=len(fl), mean_nmgy=float(m), chi2=float(np.sum(w * (fl - m) ** 2)),
                             snr=float(m * math.sqrt(np.sum(w))), visits=vl, flux=fl.tolist()))
        # ---------------- seeing per visit, D2 single-visit and stacked Gaussian vs catalogue
        st = np.flatnonzero(cat["psf"] & (rmag > 19.5) & (rmag < 22.5) & (cat["mask"] == 0))
        fwhm = []
        stack_ratio, single_psf_ratio, single_gauss_ratio = [], [], []
        for k in st:
            r2 = rmag[k] - cterm * ((gmag[k] - rmag[k]) - pivot)  # LS r -> r2 instrumental scale of this night
            fcat = 10 ** (-0.4 * (r2 - 22.5))
            S, W, ps, gs = [], [], [], []
            for v, c in zip(ok, ccds):
                sc = 10 ** (-0.4 * (zpv[v["visit"]] - 22.5))
                s = stamp(c, cat["ra"][k], cat["dec"][k], sc)
                if not np.isfinite(s[18:23, 18:23]).all():
                    continue
                ann = s[(GX ** 2 + GY ** 2 > 4) & (GX ** 2 + GY ** 2 < 3.9 ** 2)]
                sig = 1.4826 * np.nanmedian(np.abs(ann - np.nanmedian(ann)))
                if not sig > 0:
                    continue
                S.append(s); W.append(np.isfinite(s) / sig ** 2)
                g, fw = gauss_fit(s, np.isfinite(s) / sig ** 2)
                gs.append(g);
                x, y = c.sky2pix(cat["ra"][k], cat["dec"][k])
                ps.append(c.fit_flux(float(x), float(y), cfg, subtract_ls=False) * sc)
                fwhm.append((v["visit"], fw))
            if len(S) < 5:
                continue
            S, W = np.array(S), np.array(W)
            im = np.nansum(np.nan_to_num(S) * W, 0) / W.sum(0)
            g, fw = gauss_fit(im, W.sum(0))
            stack_ratio.append(g / fcat)
            single_psf_ratio.append(np.nanmedian(ps) / fcat)
            single_gauss_ratio.append(np.nanmedian(gs) / fcat)
        fw_visit = {}
        for vv, fw in fwhm:
            fw_visit.setdefault(vv, []).append(fw)
        fw_visit = {vv: float(np.median(x)) for vv, x in fw_visit.items()}
        # target flux vs seeing
        rows = C["variants"]["prior_methodA"]["nights"][night]["per_visit"]
        tf = np.array([r["f"] for r in rows]); tv = [r["visit"] for r in rows]
        fws = np.array([fw_visit.get(v, np.nan) for v in tv])
        okf = np.isfinite(fws)
        corr = float(np.corrcoef(tf[okf], fws[okf])[0, 1]) if okf.sum() > 3 else None
        ch = np.array([q["chi2"] / (q["n"] - 1) for q in ctrl])
        tchi = C["variants"]["prior_methodA"]["nights"][night]["chi2"] / (len(rows) - 1)
        # control correlation with seeing (same statistic as for the target)
        cc = []
        for q in ctrl:
            fq = np.array([fw_visit.get(v, np.nan) for v in q["visits"]])
            mm = np.isfinite(fq)
            if mm.sum() > 3:
                cc.append(np.corrcoef(np.array(q["flux"])[mm], fq[mm])[0, 1])
        cc = np.array(cc)
        out[night] = dict(
            controls=dict(n=len(ctrl), median_chi2_dof=float(np.median(ch)) if len(ch) else None,
                          frac_chi2dof_gt2=float(np.mean(ch > 2)) if len(ch) else None,
                          frac_chi2dof_ge_target=float(np.mean(ch >= tchi)) if len(ch) else None,
                          median_corr_flux_vs_fwhm=float(np.median(cc)) if len(cc) else None,
                          frac_abs_corr_ge_target=None, sources=ctrl),
            target_chi2_dof=C["variants"]["prior_methodA"]["nights"][night]["chi2"] / (len(rows) - 1),
            fwhm_arcsec_per_visit=fw_visit, corr_target_flux_vs_fwhm=corr,
            d2=dict(n_stars=len(stack_ratio), stack_gauss_over_catalogue=float(np.median(stack_ratio)) if stack_ratio else None,
                    single_psf_over_catalogue=float(np.median(single_psf_ratio)) if single_psf_ratio else None,
                    single_gauss_over_catalogue=float(np.median(single_gauss_ratio)) if single_gauss_ratio else None))
        # ---------------- D1 (2020-10-14 only: cached warps)
        if night == "03209":
            import sep
            d1 = []
            for v, c in zip(ok, ccds):
                wp = a.warps / f"warp-{v['visit']}.fits"
                if not wp.exists():
                    continue
                with fits.open(wp) as h:
                    im = h[1].data.astype(np.float64)
                    mk = h[2].data
                    flag = sum(1 << h[2].header[f"MP_{q}"] for q in hsc_forced.BADBITS if f"MP_{q}" in h[2].header)
                    zp27 = 2.5 * math.log10(h[0].header["FLUXMAG0"])
                    ww = WCS(h[1].header).celestial
                bad = ((mk & flag) != 0) | ~np.isfinite(im)
                im = np.where(bad, 0, im)
                bk = sep.Background(np.ascontiguousarray(im.astype(np.float32)), mask=bad, bw=100, bh=100)
                ims = im - bk.back()
                obj = sep.extract(ims.astype(np.float32), 20, err=bk.globalrms, mask=bad, minarea=15)
                rad = 2.5 / PIX
                for o in obj:
                    if o["flag"] or o["peak"] > 0.5 * np.nanmax(im):
                        continue
                    fw_, _, flw = sep.sum_circle(ims.astype(np.float32), [o["x"]], [o["y"]], rad, mask=bad)
                    if flw[0] or fw_[0] <= 0:
                        continue
                    ra, dec = ww.pixel_to_world_values(o["x"], o["y"])
                    x, y = c.sky2pix(ra, dec)
                    fc, _, flc = sep.sum_circle(c.img.astype(np.float32), [float(x)], [float(y)], rad, mask=c.bad)
                    if flc[0] or fc[0] <= 0:
                        continue
                    m_w = zp27 - 2.5 * math.log10(fw_[0])
                    m_c = zpv[v["visit"]] - 2.5 * math.log10(fc[0])  # r2 instrumental -> DECam r at g-r = pivot
                    d1.append((v["visit"], float(m_w - m_c), float(m_c)))
            arr = np.array([q[1] for q in d1 if q[2] < 23])
            out[night]["d1"] = dict(n=len(arr), median_warp_minus_corr_mag=float(np.median(arr)) if len(arr) else None,
                                    robust_scatter=float(1.4826 * np.median(np.abs(arr - np.median(arr)))) if len(arr) else None,
                                    note="aperture 2.5 arcsec, sources brighter than 23 mag; warp zp from FLUXMAG0, CORR zp from LS (DECam r at g-r=0.9)")
        if corr is not None and len(cc):
            out[night]["controls"]["frac_abs_corr_ge_target"] = float(np.mean(np.abs(cc) >= abs(corr)))
        print(night, {k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != "sources"})
                      for k, v in out[night].items() if k != "fwhm_arcsec_per_visit"}, flush=True)
    a.out.write_text(json.dumps(out, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
