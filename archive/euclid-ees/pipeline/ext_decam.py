"""DECam instcal handling for PLAN_EXT B/C: per-CCD Gaia DR3 astrometric re-calibration, zero points,
motion-shifted resampled stacks on a tangent-plane grid, matched-filter S/N maps.

usage: python3 ext_decam.py calib     # astrometry + zero point for every fetched exposure -> work/decam/calib.json
"""
import glob
import json
import os
import sys
import warnings

import numpy as np
import sep
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy import ndimage
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree

from common import WORK, log

warnings.simplefilter("ignore", FITSFixedWarning)
warnings.simplefilter("ignore", RuntimeWarning)
D = os.path.join(WORK, "decam")
PIX = 0.2              # stack grid, arcsec / px
sep.set_extract_pixstack(3_000_000)


def gaia(epoch_jd):
    g = json.load(open(os.path.join(WORK, "gaia_p5.json")))
    f = lambda x: float(x) if x not in ("", None) else np.nan     # noqa: E731
    ra = np.array([f(x["ra"]) for x in g])
    de = np.array([f(x["dec"]) for x in g])
    pmra = np.nan_to_num(np.array([f(x["pmra"]) for x in g]))
    pmde = np.nan_to_num(np.array([f(x["pmdec"]) for x in g]))
    dt = (epoch_jd - 2457389.0) / 365.25      # Gaia DR3 epoch J2016.0
    de2 = de + pmde * dt / 3.6e6
    ra2 = ra + pmra * dt / 3.6e6 / np.cos(np.radians(de))
    out = dict(ra=ra2, dec=de2, g=np.array([f(x["gmag"]) for x in g]), ruwe=np.array([f(x["ruwe"]) for x in g]))
    for b in "griz":
        out[b + "_sdss"] = np.array([f(x[f"{b}_sdss_mag"]) for x in g])
    gr = out["g_sdss"] - out["r_sdss"]
    iz = out["i_sdss"] - out["z_sdss"]
    ok = (gr > 0.2) & (gr < 1.2)
    out["dec_g"] = np.where(ok, out["g_sdss"] - 0.104 * gr + 0.01, np.nan)     # DES DR1 transformations (D8)
    out["dec_r"] = np.where(ok, out["r_sdss"] - 0.102 * gr + 0.02, np.nan)
    out["dec_i"] = np.where(ok, out["i_sdss"] - 0.256 * iz + 0.02, np.nan)
    out["dec_z"] = np.where(ok, out["z_sdss"] - 0.086 * iz + 0.01, np.nan)
    return out


def exposures():
    out = []
    for p in sorted(glob.glob(os.path.join(D, "c4d_*_image.fits"))):
        k = os.path.basename(p).split("_")
        dq = p.replace("_image.fits", "_dqmask.fits")
        out.append(dict(key="_".join(k[:3]), band=k[3], img=p, dq=dq if os.path.exists(dq) else None))
    return out


def mid_jd(h0):
    t = Time(h0["DATE-OBS"], scale="utc")
    return float(t.jd + h0["EXPTIME"] / 2 / 86400)


def poly_terms(x, y, order):
    x, y = (x - 1024) / 1024, (y - 2048) / 2048
    return np.column_stack([x ** i * y ** j for i in range(order + 1) for j in range(order + 1 - i)])


def fit_ccd(sub, rms, w, G, sat):
    """Astrometric polynomial correction (pixel offsets measured-predicted vs predicted pixel)."""
    obj = sep.extract(sub, 10.0, err=rms, minarea=8)
    if len(obj) < 10:
        return None
    flux, ferr, _ = sep.sum_circle(sub, obj["x"], obj["y"], 6.0, err=rms)
    snr = flux / ferr
    good = (obj["flag"] == 0) & (obj["peak"] < 0.7 * sat) & (snr > 20)
    sig = 2.0 / 2.35 * np.ones(good.sum())
    xw, yw, fl = sep.winpos(sub, obj["x"][good], obj["y"][good], sig)
    snr = snr[good]
    ra, de = w.all_pix2world(xw, yw, 0)
    sel = np.isfinite(G["ra"]) & (np.nan_to_num(G["ruwe"], nan=9) < 1.4)
    tree = cKDTree(np.column_stack([G["ra"][sel] * np.cos(np.radians(de.mean())), G["dec"][sel]]))
    d, j = tree.query(np.column_stack([ra * np.cos(np.radians(de.mean())), de]), distance_upper_bound=1.0 / 3600)
    m = np.isfinite(d)
    if m.sum() < 15:
        return None
    gx, gy = w.all_world2pix(G["ra"][sel][j[m]], G["dec"][sel][j[m]], 0)
    x, y, s = xw[m], yw[m], snr[m]
    dx, dy = x - gx, y - gy
    # clip gross outliers
    r = np.hypot(dx - np.median(dx), dy - np.median(dy))
    k = r < max(5 * 1.4826 * np.median(r), 0.3)
    gx, gy, dx, dy, s = gx[k], gy[k], dx[k], dy[k], s[k]
    best, rng = None, np.random.default_rng(1)
    fold = rng.integers(0, 5, len(gx))
    cv = {}
    for order in range(0, 4):
        A = poly_terms(gx, gy, order)
        if len(gx) < 3 * A.shape[1]:
            break
        res = []
        for f in range(5):
            tr, te = fold != f, fold == f
            cx = np.linalg.lstsq(A[tr], dx[tr], rcond=None)[0]
            cy = np.linalg.lstsq(A[tr], dy[tr], rcond=None)[0]
            res.append(np.concatenate([dx[te] - A[te] @ cx, dy[te] - A[te] @ cy]))
        cv[order] = float(np.sqrt(np.mean(np.concatenate(res) ** 2)))
    order = 0
    for o in sorted(cv):
        if o > 0 and cv[o] < 0.95 * cv[order]:
            order = o
    A = poly_terms(gx, gy, order)
    cx = np.linalg.lstsq(A, dx, rcond=None)[0]
    cy = np.linalg.lstsq(A, dy, rcond=None)[0]
    rx, ry = dx - A @ cx, dy - A @ cy
    scale = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    bright = s > 50
    rms_b = (float(1.4826 * np.median(np.abs(rx[bright])) * scale * 1000),
             float(1.4826 * np.median(np.abs(ry[bright])) * scale * 1000)) if bright.sum() > 5 else (None, None)
    return dict(order=order, cx=cx.tolist(), cy=cy.tolist(), n=int(len(gx)), n_bright=int(bright.sum()),
                rms_bright_mas=rms_b, rms_all_mas=(float(np.std(rx) * scale * 1000), float(np.std(ry) * scale * 1000)),
                raw_offset_mas=(float(np.median(dx) * scale * 1000), float(np.median(dy) * scale * 1000)),
                cv_mas={o: v * scale * 1000 for o, v in cv.items()})


def zp_ccd(sub, rms, w, G, band, sat):
    obj = sep.extract(sub, 10.0, err=rms, minarea=8)
    if len(obj) == 0:
        return []
    good = (obj["flag"] == 0) & (obj["peak"] < 0.5 * sat)
    f, fe, _ = sep.sum_circle(sub, obj["x"][good], obj["y"][good], 22.0, err=rms)    # r = 5.8"
    ra, de = w.all_pix2world(obj["x"][good], obj["y"][good], 0)
    ref = G["dec_" + band]
    sel = np.isfinite(ref) & (np.nan_to_num(G["ruwe"], nan=9) < 1.4)
    tree = cKDTree(np.column_stack([G["ra"][sel] * np.cos(np.radians(de.mean())), G["dec"][sel]]))
    d, j = tree.query(np.column_stack([ra * np.cos(np.radians(de.mean())), de]), distance_upper_bound=1.0 / 3600)
    m = np.isfinite(d) & (f > 0) & (f / fe > 50)
    return list(ref[sel][j[m]] + 2.5 * np.log10(f[m]))


def load_exposure(e, need_ccds=None):
    hl = fits.open(e["img"])
    dq = fits.open(e["dq"]) if e["dq"] else None
    h0 = hl[0].header
    ccds = {}
    for k in range(1, len(hl)):
        h = hl[k].header
        name = h["EXTNAME"]
        if need_ccds and name not in need_ccds:
            continue
        img = hl[k].data.astype(np.float32)
        mask = (dq[name].data != 0) if dq else ~np.isfinite(img)
        ccds[name] = dict(img=img, mask=mask | ~np.isfinite(img), hdr=h, wcs=WCS(h))
    return h0, ccds


def calib():
    out = {}
    p = os.path.join(D, "calib.json")
    if os.path.exists(p):
        out = json.load(open(p))
    for e in exposures():
        if e["key"] in out:
            continue
        h0, ccds = load_exposure(e)
        jd = mid_jd(h0)
        G = gaia(jd)
        res, zps = {}, []
        for name, c in ccds.items():
            img = np.ascontiguousarray(np.nan_to_num(c["img"]), dtype=np.float32)
            bkg = sep.Background(img, mask=c["mask"], bw=64, bh=64)
            sub = img - bkg.back()
            rms = bkg.rms()
            sat = float(c["hdr"].get("SATURATA", 40000)) - float(c["hdr"].get("AVSKY", 0))
            r = fit_ccd(sub, rms, c["wcs"], G, sat)
            res[name] = r
            zps += zp_ccd(sub, rms, c["wcs"], G, e["band"], sat)
        zps = np.array(zps)
        zp = float(np.median(zps)) if len(zps) >= 10 else None
        out[e["key"]] = dict(band=e["band"], jd_mid=jd, exptime=h0["EXPTIME"], date_obs=h0["DATE-OBS"],
                             seeing=h0.get("SEEING"), airmass=h0.get("AIRMASS"), photdpth=h0.get("PHOTDPTH"),
                             magzero_hdr=h0.get("MAGZERO"), zp=zp if zp else h0.get("MAGZERO"), zp_source="gaia" if zp else "header",
                             zp_n=int(len(zps)), zp_scatter=float(1.4826 * np.median(np.abs(zps - np.median(zps)))) if len(zps) else None,
                             ccds=res)
        rb = [v["rms_bright_mas"] for v in res.values() if v and v["rms_bright_mas"][0]]
        log(e["key"], e["band"], "zp %.3f (hdr %.3f, n=%d)" % (out[e["key"]]["zp"], h0.get("MAGZERO"), len(zps)),
            "astrometry bright rms (median over CCDs) %.1f/%.1f mas" % tuple(np.median(np.array(rb), 0)) if rb else "")
        json.dump(out, open(p, "w"), indent=1)


# ---------------------------------------------------------------- stacking

class Grid:
    """Tangent-plane grid centred on (ra0, dec0), PIX arcsec/px, n x n."""

    def __init__(self, ra0, dec0, n):
        self.ra0, self.dec0, self.n = ra0, dec0, n
        w = WCS(naxis=2)
        w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        w.wcs.crval = [ra0, dec0]
        w.wcs.crpix = [(n + 1) / 2, (n + 1) / 2]
        w.wcs.cdelt = [-PIX / 3600, PIX / 3600]
        self.wcs = w

    def sky2pix(self, ra, dec):
        x, y = self.wcs.all_world2pix(ra, dec, 0)
        return x, y

    def pix2sky(self, x, y):
        return self.wcs.all_pix2world(x, y, 0)


def corrected_world2pix(c, cal, ra, dec):
    x, y = c["wcs"].all_world2pix(ra, dec, 0)
    if cal:
        A = poly_terms(x, y, cal["order"])
        x = x + A @ np.array(cal["cx"])
        y = y + A @ np.array(cal["cy"])
    return x, y


def resample(c, cal, grid, rate, dt_h, step=16):
    """Bilinear resampling of one CCD onto the grid, with the grid moving at `rate` (arcsec/h east, north)
    for dt_h hours.  Returns (img, valid) on the grid."""
    n = grid.n
    ys = np.arange(0, n + step, step)
    xs = np.arange(0, n + step, step)
    X, Y = np.meshgrid(xs, ys)
    ra, de = grid.pix2sky(X.ravel(), Y.ravel())
    de = de + rate[1] * dt_h / 3600
    ra = ra + rate[0] * dt_h / 3600 / np.cos(np.radians(de))
    px, py = corrected_world2pix(c, cal, ra, de)
    px, py = px.reshape(X.shape), py.reshape(X.shape)
    yy, xx = np.mgrid[0:n, 0:n]
    cx = ndimage.map_coordinates(px, [yy / step, xx / step], order=1)
    cy = ndimage.map_coordinates(py, [yy / step, xx / step], order=1)
    ny, nx = c["sub"].shape
    inside = (cx > 1) & (cx < nx - 2) & (cy > 1) & (cy < ny - 2)
    if not inside.any():
        return None, None
    img = ndimage.map_coordinates(c["sub"], [cy, cx], order=1, mode="constant", cval=0)
    bad = ndimage.map_coordinates(c["mask"].astype(np.float32), [cy, cx], order=1, mode="constant", cval=1)
    return img, inside & (bad < 0.01)


def prepare(e, cal, need_ccds):
    h0, ccds = load_exposure(e, need_ccds)
    for name, c in ccds.items():
        img = np.ascontiguousarray(np.nan_to_num(c["img"]), dtype=np.float32)
        bkg = sep.Background(img, mask=c["mask"], bw=64, bh=64)
        c["sub"] = img - bkg.back()
        c["rms"] = float(bkg.globalrms)
        sat = float(c["hdr"].get("SATURATA", 40000))
        c["mask"] = c["mask"] | (img > 0.8 * sat)
    return h0, ccds


def stack(frames, grid, rate, t_ref, color_offset=None):
    """frames: list of (exposure-dict, calib-entry, ccds). Flux normalised to ZP=30 (AB, band of each frame);
    color_offset: dict band -> mag added to convert that band to the stack's reference band
    (e.g. {'i': 0.25} means r = i + 0.25, i.e. i fluxes scaled by 10**(-0.4*0.25))."""
    num = np.zeros((grid.n, grid.n))
    den = np.zeros((grid.n, grid.n))
    for e, cal, ccds in frames:
        s = 10 ** (0.4 * (30 - cal["zp"]))
        if color_offset and e["band"] in color_offset:
            s *= 10 ** (-0.4 * color_offset[e["band"]])
        dt_h = (cal["jd_mid"] - t_ref) * 24
        for name, c in ccds.items():
            img, ok = resample(c, cal["ccds"].get(name), grid, rate, dt_h)
            if img is None:
                continue
            w = 1 / (c["rms"] * s) ** 2
            num[ok] += w * s * img[ok]
            den[ok] += w
    with np.errstate(invalid="ignore", divide="ignore"):
        im = np.where(den > 0, num / den, 0.0)
    return im, den


def accumulate(acc, e, cal, ccds, grid, rate, t_ref, color_offset=None):
    """Add one exposure to a (num, den) accumulator; same weighting as stack()."""
    num, den = acc
    s = 10 ** (0.4 * (30 - cal["zp"]))
    if color_offset and e["band"] in color_offset:
        s *= 10 ** (-0.4 * color_offset[e["band"]])
    dt_h = (cal["jd_mid"] - t_ref) * 24
    for name, c in ccds.items():
        img, ok = resample(c, cal["ccds"].get(name), grid, rate, dt_h)
        if img is None:
            continue
        w = 1 / (c["rms"] * s) ** 2
        num[ok] += w * s * img[ok]
        den[ok] += w


def psf_from_stack(im, den, grid, G, half=15):
    """Median normalised profile of unsaturated isolated Gaia stars (G 17-20) in the stack."""
    x, y = grid.sky2pix(G["ra"], G["dec"])
    sel = (G["g"] > 17) & (G["g"] < 20) & (x > half + 2) & (x < grid.n - half - 3) & (y > half + 2) & (y < grid.n - half - 3)
    stamps = []
    for xi, yi in zip(x[sel], y[sel]):
        ix, iy = int(round(xi)), int(round(yi))
        st = im[iy - half - 2:iy + half + 3, ix - half - 2:ix + half + 3]
        dw = den[iy - half - 2:iy + half + 3, ix - half - 2:ix + half + 3]
        if (dw <= 0).any():
            continue
        cy, cx = ndimage.center_of_mass(np.clip(st[half - 3:half + 8, half - 3:half + 8], 0, None))
        sh = (half + 2 - (cy + half - 3), half + 2 - (cx + half - 3))
        st = ndimage.shift(st, sh, order=3)[2:-2, 2:-2]
        tot = st.sum()
        if tot <= 0:
            continue
        stamps.append(st / tot)
    if len(stamps) < 5:
        return None, 0
    P = np.median(np.array(stamps), 0)
    P = np.clip(P, 0, None)
    return P / P.sum(), len(stamps)


def snr_map(im, den, P):
    """Optimal PSF flux and S/N maps; S/N rescaled by its robust std (correlated noise)."""
    ivar = den
    A = fftconvolve(im * ivar, P[::-1, ::-1], mode="same")
    B = fftconvolve(ivar, (P ** 2)[::-1, ::-1], mode="same")
    with np.errstate(invalid="ignore", divide="ignore"):
        flux = np.where(B > 0, A / B, 0)
        snr = np.where(B > 0, A / np.sqrt(B), 0)
    full = den > 0.5 * np.median(den[den > 0])
    v = snr[full]
    scale = 1.4826 * np.median(np.abs(v - np.median(v)))
    return flux, snr / scale, scale, B


def peak_refine(snr, x, y, r_px=3):
    """Highest S/N pixel within r_px of (x, y), refined with a 3x3 quadratic fit. Returns (x, y, snr)."""
    ix, iy = int(round(x)), int(round(y))
    best = None
    for j in range(iy - r_px, iy + r_px + 1):
        for i in range(ix - r_px, ix + r_px + 1):
            if (i - x) ** 2 + (j - y) ** 2 <= r_px ** 2 and 1 <= i < snr.shape[1] - 1 and 1 <= j < snr.shape[0] - 1:
                if best is None or snr[j, i] > snr[best[1], best[0]]:
                    best = (i, j)
    i, j = best
    z = snr[j - 1:j + 2, i - 1:i + 2]
    dx = 0.5 * (z[1, 0] - z[1, 2]) / (z[1, 0] - 2 * z[1, 1] + z[1, 2]) if (z[1, 0] - 2 * z[1, 1] + z[1, 2]) < 0 else 0
    dy = 0.5 * (z[0, 1] - z[2, 1]) / (z[0, 1] - 2 * z[1, 1] + z[2, 1]) if (z[0, 1] - 2 * z[1, 1] + z[2, 1]) < 0 else 0
    return i + float(np.clip(dx, -0.5, 0.5)), j + float(np.clip(dy, -0.5, 0.5)), float(snr[j, i])


if __name__ == "__main__":
    dict(calib=calib)[sys.argv[1]]()
