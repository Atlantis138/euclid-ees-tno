"""PLAN_EXT B3-B4 (known TNOs) and C2-C4 (candidates): DECam stacks along the Euclid->W84 parallax line.

usage: python3 ext_bc_search.py known          -> work/bc/known_N.json (+ npz stamps)
       python3 ext_bc_search.py cand [N ...]   -> work/bc/cand_N.json
"""
import json
import os
import sys
import urllib.parse

import numpy as np
from astropy.io import fits
from scipy import ndimage
from scipy.interpolate import CubicSpline

from common import HORIZONS, WORK, get, log
from ext_common import AS, Observers, fit_track, offsets, predict, tracks
import ext_decam as X

OUT = os.path.join(WORK, "bc")
os.makedirs(OUT, exist_ok=True)
CAND = [19, 9, 11, 3, 1, 2, 12, 13, 15, 16, 17, 18, 21, 22]
KNOWN = {0: "2013 SE106", 10: "2015 RM279", 14: "2015 RN280", 20: "2003 QT91"}
R_I = 0.25            # r - i assumed for the r+i stack (PLAN_EXT B3)
R_Z = 0.40            # r - z assumed for the supplementary r+i+z stack (D10)
SYS_MAS = 30.0        # DECam frame systematic per coordinate (PLAN_EXT B4)
VR_MAS = 5.0
SEED = 20261210
ZP_FALLBACK = {"r": 30.565, "ri": 30.523, "riz": 30.497}   # 2013 SE106 stacks (used only if < 3 stars)
O = Observers()
T = tracks()
CAL = json.load(open(os.path.join(X.D, "calib.json")))
CCDS = json.load(open(os.path.join(X.D, "ccds.json")))


def exps_for(bands, night="231231"):
    return [e for e in X.exposures() if e["band"] in bands and night in e["key"] and e["key"] in CAL]


def t_ref_of(exps):
    """Reference epoch: plain mean of the exposure mid-times (UTC JD)."""
    return float(np.mean([CAL[e["key"]]["jd_mid"] for e in exps]))


def stacks(n, grid, rate, t_ref, recipes):
    """recipes: key -> (list of exposures, colour offsets). Each exposure is loaded once (only the CCDs
    this target needs) and added to every stack that uses it. Returns key -> (im, den)."""
    need = set(CCDS["per_target"][str(n)])
    acc = {k: [np.zeros((grid.n, grid.n)), np.zeros((grid.n, grid.n))] for k in recipes}
    allx = {}
    for k, (ex, col) in recipes.items():
        for e in ex:
            allx.setdefault(e["key"], (e, []))[1].append(k)
    for key, (e, keys) in allx.items():
        cal = CAL[key]
        h0, ccds = X.prepare(e, cal, need)
        for c in ccds.values():
            c.pop("img", None)
        for k in keys:
            col = recipes[k][1]
            X.accumulate(acc[k], e, cal, ccds, grid, rate, t_ref, col)
        del ccds
    out = {}
    for k, (num, den) in acc.items():
        with np.errstate(invalid="ignore", divide="ignore"):
            out[k] = (np.where(den > 0, num / den, 0.0), den)
    return out


def line_model(n, t_ref, dmin, dmax, nfit=48):
    """Parallax line at t_ref for observer W84: dense arrays of (invD, ra, dec), the fitted bodies' prediction
    covariances, Euclid->body distance at t_ref, and the W84 rate at each Delta."""
    t = T[n]
    inv = np.linspace(1 / dmax, 1 / dmin, nfit)
    ra, de, cov, dist, rate, chi2 = [], [], [], [], [], []
    for iv in inv:
        b, p, c, x2, dof = fit_track(O, t, 1 / iv)
        r, d, cv = predict(b, p, c, "w84", t_ref)
        ra.append(r[0])
        de.append(d[0])
        cov.append(cv[0])
        X0, V = b.state(p)
        rE = O.pos("euclid", t_ref)[0]
        tau = 0
        for _ in range(3):
            Xt = X0 + V * (t_ref - tau - b.t0)
            tau = np.linalg.norm(Xt - rE) / 173.1446
        dist.append(float(np.linalg.norm(Xt - rE)))
        r2, d2 = b.radec(p, "w84", np.array([t_ref - 0.5 / 24, t_ref + 0.5 / 24]))
        vx, vy = offsets(r2[1], d2[1], r2[0], d2[0])
        rate.append((float(vx), float(vy)))
        chi2.append(x2)
    dense = np.linspace(1 / dmax, 1 / dmin, 8000)
    sra = CubicSpline(inv, np.unwrap(np.radians(ra)))
    sde = CubicSpline(inv, de)
    sdist = CubicSpline(inv, dist)
    return dict(inv=dense, ra=np.degrees(sra(dense)) % 360, dec=sde(dense), dist=sdist(dense),
                fit_inv=inv, fit_cov=np.array(cov), fit_rate=np.array(rate), fit_chi2=np.array(chi2), fit_dof=dof)


def horizons_w84(name, jd):
    q = {"format": "json", "COMMAND": f"'DES={name};'", "CENTER": "'W84'", "EPHEM_TYPE": "OBSERVER",
         "TLIST": f"'{jd:.6f}'", "TIME_TYPE": "UT", "QUANTITIES": "'1,3,9,20,36,37'", "CSV_FORMAT": "YES",
         "OBJ_DATA": "NO", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES"}
    q2 = dict(q, CENTER="'500@-680'", QUANTITIES="'20,39'")
    res = []
    for qq in (q, q2):
        txt = json.loads(get(HORIZONS + "?" + urllib.parse.urlencode(qq)).decode())["result"]
        hdr = [c.strip() for c in txt.split("$$SOE")[0].strip().splitlines()[-2].split(",")]
        row = [c.strip() for c in txt.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")]
        res.append(dict(zip(hdr, row)))
    return res


def sample(arr, x, y, order=1):
    return ndimage.map_coordinates(arr, [np.atleast_1d(y), np.atleast_1d(x)], order=order, mode="constant", cval=0)


class Ctx:
    """Stacks and S/N maps for one target."""

    def __init__(self, n, dmin, dmax, margin=135):
        self.n = n
        ex_r, ex_i, ex_z = exps_for("r"), exps_for("i"), exps_for("z")
        ex30 = exps_for("r", night="231230")
        self.t_ref = t_ref_of(ex_r + ex_i)
        self.L = line_model(n, self.t_ref, dmin, dmax)
        # grid: centre of the line, big enough for the line plus the fake-line shifts
        k40 = np.argmin(abs(1 / self.L["fit_inv"] - 40))
        self.rate = tuple(self.L["fit_rate"][k40])
        ra_c, de_c = np.mean(self.L["ra"][[0, -1]]), np.mean(self.L["dec"][[0, -1]])
        lx, ly = offsets(self.L["ra"], self.L["dec"], ra_c, de_c)
        half = max(np.abs(lx).max(), np.abs(ly).max()) + margin
        self.grid = X.Grid(ra_c, de_c, int(2 * half / X.PIX) + 1)
        self.G = X.gaia(self.t_ref)
        rec = {"ri": (ex_r + ex_i, {"i": R_I}), "r": (ex_r, None)}
        if ex_z:
            rec["riz"] = (ex_r + ex_i + ex_z, {"i": R_I, "z": R_Z})
        S = stacks(n, self.grid, self.rate, self.t_ref, rec)
        # 12-30 r, not shifted, for the static check
        S30 = stacks(n, self.grid, (0.0, 0.0), t_ref_of(ex30), {"r30": (ex30, None)})["r30"]
        self.st = {}
        for key, (im, den) in S.items():
            P, npsf = X.psf_from_stack(im, den, self.grid, self.G)
            flux, snr, scale, B = X.snr_map(im, den, P)
            self.st[key] = dict(im=im, den=den, P=P, npsf=npsf, flux=flux, snr=snr, scale=scale)
            self.st[key]["zp"] = self.flux_zp(key)
        im, den = S30
        P, _ = X.psf_from_stack(im, den, self.grid, self.G)
        if P is None:
            P = self.st["r"]["P"]
        _, snr, _, _ = X.snr_map(im, den, P)
        self.st["r30"] = dict(im=im, den=den, snr=snr, n=len(ex30))
        self.nz = len(ex_z)
        self.lx, self.ly = self.grid.sky2pix(self.L["ra"], self.L["dec"])
        P = self.st["ri"]["P"]
        yy, xx = np.mgrid[:P.shape[0], :P.shape[1]]
        c = (P.shape[0] - 1) / 2
        self.sig_psf_px = float(np.sqrt((P * ((xx - c) ** 2 + (yy - c) ** 2)).sum() / 2))

    def flux_zp(self, key):
        """Magnitude zero point of the PSF-flux map from Gaia-XP r magnitudes of unsaturated stars.
        Falls back to looser cuts, then to ZP_FALLBACK (median of the stacks that calibrated)."""
        s = self.st[key]
        x, y = self.grid.sky2pix(self.G["ra"], self.G["dec"])
        m = np.isfinite(self.G["dec_r"]) & (x > 20) & (x < self.grid.n - 20) & (y > 20) & (y < self.grid.n - 20)
        f = sample(s["flux"], x[m], y[m])
        sn = sample(s["snr"], x[m], y[m])
        for snmin, rmin in ((30, 16.0), (15, 15.5)):
            ok = (f > 0) & (sn > snmin) & (self.G["dec_r"][m] > rmin)
            if ok.sum() >= 3:
                s["zp_n"] = int(ok.sum())
                return float(np.median(self.G["dec_r"][m][ok] + 2.5 * np.log10(f[ok])))
        s["zp_n"] = 0
        return ZP_FALLBACK[key]

    def mag(self, key, x, y):
        f = float(sample(self.st[key]["flux"], x, y)[0])
        sn = float(sample(self.st[key]["snr"], x, y)[0])
        return (self.st[key]["zp"] - 2.5 * np.log10(f) if f > 0 else None), sn, f

    def static(self, x, y):
        """PLAN_EXT C3: LS DR10 r,i and DECam 12-30 r; S/N >= 3 within 1.0" -> static."""
        r_px = 1.0 / X.PIX
        s30 = self.st["r30"]
        if s30["den"][int(round(y)), int(round(x))] > 0:
            _, _, sn30 = X.peak_refine(s30["snr"], x, y, r_px=int(r_px))
        else:
            sn30 = None
        ra, de = self.grid.pix2sky(x, y)
        ls = ls_check(float(ra), float(de))
        is_static = bool((sn30 is not None and sn30 >= 3) or any((v or 0) >= 3 for v in ls.values()))
        return dict(decam_1230_snr=sn30, ls_dr10=ls, static=is_static)

    def line_search(self, dx=0.0, dy=0.0, key="ri", thresh=4.0, veto=True):
        """Search along the line shifted by (dx, dy) arcsec. Returns the best non-static peak and the profile."""
        x = self.lx + dx / X.PIX
        y = self.ly + dy / X.PIX
        s = self.st[key]
        prof = sample(s["snr"], x, y)
        cov = sample(s["den"], x, y) > 0
        prof[~cov] = 0
        # local maxima along the line, separated by at least 1.2" on the sky
        order = np.argsort(-prof)
        peaks, taken = [], []
        for k in order:
            if prof[k] < 2.0 or len(peaks) >= 40:
                break
            if any(np.hypot(x[k] - x[j], y[k] - y[j]) * X.PIX < 1.2 for j in taken):
                continue
            taken.append(k)
            px, py, psn = X.peak_refine(s["snr"], x[k], y[k], r_px=3)
            # project the refined position on the line: nearest dense point
            j = int(np.argmin(np.hypot(x - px, y - py)))
            perp = float(np.hypot(x[j] - px, y[j] - py) * X.PIX)
            peaks.append(dict(k=int(k), line_snr=float(prof[k]), x=px, y=py, snr2d=psn, j=j, perp_arcsec=perp))
        best, vetoed = None, []
        for pk in peaks:
            if pk["line_snr"] < thresh:
                break
            if veto:
                st = self.static(pk["x"], pk["y"])
                pk["static"] = st
                if st["static"]:
                    vetoed.append(pk)
                    continue
            best = pk
            break
        cov_frac = float(cov.mean())
        lim = None
        if cov.any():
            # 3-sigma flux limit along the covered part of the line (median), in mag
            f1 = s["scale"] * 1.0
            B = sample(s["flux"], x, y)[cov] / np.where(prof[cov] != 0, prof[cov], np.nan)
            sig = np.nanmedian(np.abs(B))
            lim = s["zp"] - 2.5 * np.log10(3 * sig) if np.isfinite(sig) and sig > 0 else None
        return dict(best=best, peaks=peaks[:6], vetoed=vetoed, coverage=cov_frac, lim3_mag=lim,
                    max_line_snr=float(prof.max()))

    def recover(self, key, x0, y0, rad, ra, de, vmag):
        """Highest non-static peak with S/N >= 5 within rad arcsec of (x0, y0)."""
        snr = self.st[key]["snr"]
        r = int(np.ceil(rad / X.PIX))
        ix, iy = int(round(x0)), int(round(y0))
        sub = snr[iy - r:iy + r + 1, ix - r:ix + r + 1]
        mx = ndimage.maximum_filter(sub, size=7)
        yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
        pk = (sub == mx) & (sub >= 5) & (np.hypot(xx + ix - x0, yy + iy - y0) * X.PIX <= rad)
        cand = sorted(zip(sub[pk], xx[pk] + ix, yy[pk] + iy), reverse=True)
        vetoed = []
        for sn, px, py in cand:
            px, py, sn = X.peak_refine(snr, px, py, r_px=1)
            st = self.static(px, py)
            if st["static"]:
                vetoed.append(dict(snr=sn, static=st))
                continue
            pra, pde = self.grid.pix2sky(px, py)
            ox, oy = offsets(pra, pde, ra, de)
            return dict(radius=rad, found=True, snr=sn, ra=float(pra), dec=float(pde), o_c_arcsec=(float(ox), float(oy)),
                        mag=self.mag(key if key != "riz" else "ri", px, py)[0], V_horizons=vmag, n_vetoed=len(vetoed))
        # not found: S/N at the predicted position
        return dict(radius=rad, found=False, snr=float(sample(snr, x0, y0)[0]), n_vetoed=len(vetoed), V_horizons=vmag,
                    o_c_arcsec=None, mag=None)

    def delta_of(self, pk, key="ri"):
        """Distance (Euclid->body at t_ref, AU) and its 1-sigma error for a peak (PLAN_EXT B4)."""
        j = pk["j"]
        L = self.L
        jj = np.clip([j - 5, j + 5], 0, len(L["inv"]) - 1)
        tx, ty = offsets(L["ra"][jj[1]], L["dec"][jj[1]], L["ra"][jj[0]], L["dec"][jj[0]])
        dpos = float(np.hypot(tx, ty))
        u = np.array([float(tx), float(ty)]) / dpos
        dinv = L["inv"][jj[1]] - L["inv"][jj[0]]
        dpos_dinv = dpos / dinv                 # arcsec per (1/AU)
        # centroid error (per coordinate): sqrt(2) * sigma_psf / SNR
        sc = np.sqrt(2) * self.sig_psf_px * X.PIX / max(pk["snr2d"], 1e-3)
        kf = int(np.argmin(abs(L["fit_inv"] - L["inv"][j])))
        cpred = L["fit_cov"][kf]
        s_pred_along = float(np.sqrt(u @ cpred @ u))
        s_along = np.sqrt(sc ** 2 + s_pred_along ** 2 + (SYS_MAS / 1000) ** 2 + (VR_MAS / 1000) ** 2)
        s_inv = s_along / abs(dpos_dinv)
        inv = L["inv"][j]
        # refine: continuous position along the line from the projection
        D = 1 / inv
        sD = s_inv / inv ** 2
        dist = float(np.interp(inv, L["inv"], L["dist"]))
        return dict(delta_t0=float(D), delta_tref=dist, sigma=float(sD * dist / D), sigma_centroid_mas=sc * 1000,
                    sigma_pred_along_mas=s_pred_along * 1000, sigma_along_mas=float(s_along * 1000),
                    arcsec_per_au=float(abs(dpos_dinv) * inv ** 2))

    def stamp(self, key, x, y, half=40):
        ix, iy = int(round(x)), int(round(y))
        a = self.st[key]["im"][max(0, iy - half):iy + half + 1, max(0, ix - half):ix + half + 1]
        return a.astype(np.float32)


_ls_cache = {}


def ls_check(ra, de):
    key = (round(ra, 5), round(de, 5))
    if key in _ls_cache:
        return _ls_cache[key]
    url = ("https://www.legacysurvey.org/viewer/fits-cutout?" +
           urllib.parse.urlencode(dict(ra=f"{ra:.6f}", dec=f"{de:.6f}", layer="ls-dr10", pixscale=0.262, bands="ri", size=128)))
    out = {}
    try:
        import io
        hd = fits.open(io.BytesIO(get(url, timeout=120)))
        cube = hd[0].data
        if cube.ndim == 2:
            cube = cube[None]
        bands = "ri"
        sig = 1.3 / 2.355 / 0.262
        yy, xx = np.mgrid[-10:11, -10:11]
        P = np.exp(-(xx ** 2 + yy ** 2) / (2 * sig ** 2))
        P /= P.sum()
        for b, im in zip(bands, cube):
            im = np.nan_to_num(im)
            if not np.any(im):
                out[b] = None
                continue
            from scipy.signal import fftconvolve
            A = fftconvolve(im - np.median(im), P[::-1, ::-1], mode="same")
            v = A[20:-20, 20:-20]
            sn = A / (1.4826 * np.median(np.abs(v - np.median(v))))
            c = 63.5
            r = 1.0 / 0.262
            yy2, xx2 = np.mgrid[:128, :128]
            m = np.hypot(xx2 - c, yy2 - c) <= r
            out[b] = float(sn[m].max())
    except Exception as ex:
        out = dict(error=str(ex)[:200])
    _ls_cache[key] = out
    return out


def run_known():
    for n, name in KNOWN.items():
        p = os.path.join(OUT, f"known_{n}.json")
        if os.path.exists(p):
            continue
        C = Ctx(n, 15, 150)
        res = dict(n=n, name=name, t_ref=C.t_ref, rate_w84=C.rate, npsf=C.st["ri"]["npsf"], n_z=C.nz,
                   psf_sigma_arcsec=C.sig_psf_px * X.PIX, zp={k: v["zp"] for k, v in C.st.items() if "zp" in v},
                   zp_n={k: v.get("zp_n") for k, v in C.st.items() if "zp" in v},
                   snr_scale={k: v["scale"] for k, v in C.st.items() if "scale" in v})
        # B3: recovery near the Horizons W84 position; static sources vetoed as in C3 (D10); decision on r+i
        hz, hz2 = horizons_w84(name, C.t_ref)
        res["horizons_w84"], res["horizons_euclid"] = hz, hz2
        ra, de = float(hz["R.A.___(ICRF)"]), float(hz["DEC____(ICRF)"])
        rad = max(1.5, float(hz.get("SMAA_3sig") or 0))
        x0, y0 = C.grid.sky2pix(ra, de)
        for key in ("ri", "r", "riz"):
            if key not in C.st:
                continue
            res["recover_" + key] = C.recover(key, float(x0), float(y0), rad, ra, de, hz.get("APmag"))
        # B4: parallax line, Horizons not used
        ls = C.line_search(key="ri", thresh=4.0, veto=True)      # same procedure as C (D9)
        res["line_ri"] = ls
        res["line_ri_noveto"] = C.line_search(key="ri", thresh=4.0, veto=False)
        if ls["best"]:
            res["parallax"] = C.delta_of(ls["best"])
            res["parallax"]["line_mag_r"] = C.mag("r", ls["best"]["x"], ls["best"]["y"])[0]
        lsr = C.line_search(key="r", thresh=4.0, veto=True)
        res["line_r"] = lsr
        if lsr["best"]:
            res["parallax_r"] = C.delta_of(lsr["best"])
        if "riz" in C.st:
            lz = C.line_search(key="riz", thresh=4.0, veto=True)
            res["line_riz"] = lz
            if lz["best"]:
                res["parallax_riz"] = C.delta_of(lz["best"], key="riz")
        res["delta_horizons"] = float(hz2["delta"])
        res["delta_horizons_sigma"] = float(hz2["RNG_3sigma"]) / 3 / 1.495978707e8
        res["line"] = dict(inv=C.L["inv"][::40].tolist(), x=C.lx[::40].tolist(), y=C.ly[::40].tolist())
        np.savez_compressed(os.path.join(OUT, f"known_{n}.npz"), ri=C.stamp("ri", *(ls["best"]["x"], ls["best"]["y"]) if ls["best"] else (C.lx[4000], C.ly[4000])),
                            snr_prof=X.ndimage.map_coordinates(C.st["ri"]["snr"], [C.ly, C.lx], order=1), inv=C.L["inv"])
        json.dump(res, open(p, "w"), indent=1, default=float)
        pr = res.get("parallax", {})
        log(n, name, "recover ri", res["recover_ri"]["found"], "S/N %.1f" % (res["recover_ri"]["snr"] or 0),
            "O-C", res["recover_ri"]["o_c_arcsec"], "parallax D=%.3f+-%.3f vs Horizons %.3f" % (
                pr.get("delta_tref", np.nan), pr.get("sigma", np.nan), res["delta_horizons"]))


def run_cand(ns):
    rng = np.random.default_rng(SEED)
    shifts = {}
    for n in CAND:            # fixed order so the shifts do not depend on which candidates are run
        sh = []
        while len(sh) < 20:
            r, a = rng.uniform(30, 120), rng.uniform(0, 2 * np.pi)
            sh.append((float(r * np.sin(a)), float(r * np.cos(a))))
        shifts[n] = sh
    for n in ns:
        p = os.path.join(OUT, f"cand_{n}.json")
        if os.path.exists(p):
            continue
        C = Ctx(n, 10, 200)
        res = dict(n=n, vis=T[n]["vis"], t_ref=C.t_ref, rate_w84=C.rate, npsf=C.st["ri"]["npsf"], n_z=C.nz,
                   zp_n={k: v.get("zp_n") for k, v in C.st.items() if "zp" in v},
                   psf_sigma_arcsec=C.sig_psf_px * X.PIX, zp={k: v["zp"] for k, v in C.st.items() if "zp" in v},
                   snr_scale={k: v["scale"] for k, v in C.st.items() if "scale" in v}, r30_frames=C.st["r30"]["n"])
        ls = C.line_search(key="ri", thresh=4.0, veto=True)
        res["line_ri"] = ls
        if ls["best"]:
            b = ls["best"]
            res["parallax"] = C.delta_of(b)
            res["mag_r"], res["snr_r"], _ = C.mag("r", b["x"], b["y"])
            ra, de = C.grid.pix2sky(b["x"], b["y"])
            res["pos"] = (float(ra), float(de))
            for band in ("g", "i", "z"):
                pass
        res["line_r"] = C.line_search(key="r", thresh=4.0, veto=True)
        if "riz" in C.st:                     # supplementary, not used for the decision (D10)
            lz = C.line_search(key="riz", thresh=4.0, veto=True)
            res["line_riz"] = lz
            if lz["best"]:
                res["parallax_riz"] = C.delta_of(lz["best"], key="riz")
                res["mag_r_at_riz"] = C.mag("r", lz["best"]["x"], lz["best"]["y"])[0]
        # g, i, z forced photometry at the r+i peak is not done: colours only for confirmed ones (C6)
        # fake lines: same search, same veto; shifted lines must stay > 10" from the real line
        fakes = []
        for dx, dy in shifts[n]:
            sx, sy = C.lx + dx / X.PIX, C.ly + dy / X.PIX
            dmin = np.min(np.hypot(sx[::20, None] - C.lx[None, ::20], sy[::20, None] - C.ly[None, ::20])) * X.PIX
            if dmin <= 10:
                fakes.append(dict(shift=(dx, dy), skipped="within 10\" of the real line"))
                continue
            f = C.line_search(dx, dy, key="ri", thresh=4.0, veto=True)
            fakes.append(dict(shift=(dx, dy), hit=f["best"] is not None, max_line_snr=f["max_line_snr"],
                              best_snr=f["best"]["line_snr"] if f["best"] else None, n_vetoed=len(f["vetoed"]),
                              coverage=f["coverage"]))
        res["fakes"] = fakes
        np.savez_compressed(os.path.join(OUT, f"cand_{n}.npz"),
                            ri=C.stamp("ri", ls["best"]["x"], ls["best"]["y"]) if ls["best"] else C.stamp("ri", C.lx[4000], C.ly[4000]),
                            snr_prof=X.ndimage.map_coordinates(C.st["ri"]["snr"], [C.ly, C.lx], order=1), inv=C.L["inv"])
        json.dump(res, open(p, "w"), indent=1, default=float)
        nh = sum(1 for f in fakes if f.get("hit"))
        log(n, "VIS %.2f" % T[n]["vis"], "best", None if not ls["best"] else
            "S/N %.1f D=%.1f+-%.1f r=%s" % (ls["best"]["line_snr"], res["parallax"]["delta_tref"], res["parallax"]["sigma"],
                                           res["mag_r"]), "vetoed", len(ls["vetoed"]), "fake hits %d/%d" % (nh, len(fakes)),
            "lim3 %.2f" % (ls["lim3_mag"] or np.nan))


if __name__ == "__main__":
    if sys.argv[1] == "known":
        run_known()
    else:
        run_cand([int(a) for a in sys.argv[2:]] or CAND)
