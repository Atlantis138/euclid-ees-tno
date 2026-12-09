"""S3: timing and WCS self-check with bright numbered main-belt asteroids.

For each asteroid found on a single-exposure quadrant (work/mba_<obs>.json,
made by the exploratory search recorded in DECISIONS.md), download only that
quadrant's science layer (HTTP range), fit a trailed-PSF model, convert the
trail midpoint to RA/Dec with the quadrant's TPV WCS, and compare it with the
Horizons track seen from Euclid. The along-track offset divided by the rate
gives the timing offset of the exposure midpoint assumed as start + EXPTIME/2.

usage: python3 euclid-ees/pipeline/05_timing.py OBS DETFILE   (e.g. 66306 '-00-1-')
Output: data/timing.json (appended per asteroid/exposure)
"""
import json
import os
import pickle
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.optimize import least_squares
from scipy.special import erf

from common import DATA, WORK, get, load, log, s3_url, save, fits_index
import importlib

warnings.simplefilter("ignore", FITSFixedWarning)
P = importlib.import_module("02_predict")


def trail_model(p, xx, yy):
    xc, yc, L, th, f, s, b = p
    ux, uy = np.cos(th), np.sin(th)
    dx, dy = xx - xc, yy - yc
    a = dx * ux + dy * uy            # along-trail
    c = -dx * uy + dy * ux           # cross-trail
    along = 0.5 * (erf((a + L / 2) / (np.sqrt(2) * s)) - erf((a - L / 2) / (np.sqrt(2) * s)))
    return b + f / max(L, 1e-3) * along * np.exp(-0.5 * c ** 2 / s ** 2) / (np.sqrt(2 * np.pi) * s)


def fit(cut, x0, y0, L0, th0):
    yy, xx = np.mgrid[:cut.shape[0], :cut.shape[1]]
    good = np.isfinite(cut)
    bg = np.nanmedian(cut)
    f0 = np.nansum(cut - bg)
    p0 = [x0, y0, L0, th0, f0, 0.9, bg]
    res = least_squares(lambda p: (trail_model(p, xx, yy) - cut)[good], p0, x_scale="jac")
    J = res.jac
    cov = np.linalg.pinv(J.T @ J) * (res.fun ** 2).sum() / (good.sum() - len(p0))
    return res.x, np.sqrt(np.diag(cov))


def main(argv):
    oid, tag = argv[0], argv[1]
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    o = inv[oid]
    det = [n for n, s in o["det"] if tag in n][0]
    frame = [f for f in o["vis"] if f["file"].startswith(det.split("__")[0])][0]
    ipath = os.path.join(WORK, f"det_{oid}{tag.replace('-', '_')}.idx.pkl")
    if os.path.exists(ipath):
        idx = pickle.load(open(ipath, "rb"))
    else:
        e = fits_index(s3_url(oid, det, "VIS_QUAD"))
        idx = [(x["hdu"], x["header"].tostring(), x["hdr_start"], x["data_start"], x["data_bytes"]) for x in e]
        pickle.dump(idx, open(ipath, "wb"))
    prim = fits.Header.fromstring(idx[0][1])
    t_start = frame["mjd"] + 2400000.5
    exp = float(prim["EXPTIME"])
    results = load("timing.json")["rows"] if os.path.exists(os.path.join(DATA, "timing.json")) else []
    for m in load(os.path.join(WORK, f"mba_{oid}.json")):
        from astropy.time import Time
        # Horizons track around the exposure, 1-min steps, interpolated
        jd0 = t_start - 600 / 86400
        jd1 = t_start + (exp + 600) / 86400
        T0 = Time(jd0, format="jd", scale="utc").iso[:16]
        T1 = Time(jd1, format="jd", scale="utc").iso[:16]
        eph = P.ephem(m["num"], m["name"], t0=T0, t1=T1, step="1m")[1]
        j = np.array([float(e["Date_________JDUT"]) for e in eph])
        ra = np.array([float(e["R.A.___(ICRF)"]) for e in eph])
        de = np.array([float(e["DEC____(ICRF)"]) for e in eph])
        tmid = t_start + exp / 2 / 86400
        a_mid, d_mid = np.interp(tmid, j, ra), np.interp(tmid, j, de)
        q, w, half_need = None, None, 0
        for x in idx[1:]:
            h = fits.Header.fromstring(x[1])
            if not str(h.get("EXTNAME", "")).endswith("SCI"):
                continue
            ww = WCS(h)
            px, py = ww.all_world2pix(a_mid, d_mid, 0)
            if 40 < px < h["NAXIS1"] - 40 and 40 < py < h["NAXIS2"] - 40:
                q, w = x, ww
                break
        if q is None:
            log(m["name"], "not on a quadrant in", det)
            continue
        raw = get(s3_url(oid, det, "VIS_QUAD"), headers={"Range": f"bytes={q[3]}-{q[3] + q[4] - 1}"})
        img = np.frombuffer(raw, ">f4").reshape(h["NAXIS2"], h["NAXIS1"]).astype(float)
        m = dict(m, ext=h["EXTNAME"])
        xs, ys = w.all_world2pix([np.interp(t_start, j, ra), np.interp(t_start + exp / 86400, j, ra)],
                                 [np.interp(t_start, j, de), np.interp(t_start + exp / 86400, j, de)], 0)
        xm, ym = w.all_world2pix(a_mid, d_mid, 0)
        L0 = float(np.hypot(xs[1] - xs[0], ys[1] - ys[0]))
        th0 = float(np.arctan2(ys[1] - ys[0], xs[1] - xs[0]))
        half = int(L0 / 2 + 25)
        xi, yi = int(round(float(xm))), int(round(float(ym)))
        cut = img[yi - half:yi + half + 1, xi - half:xi + half + 1]
        p, e = fit(cut, float(xm) - xi + half, float(ym) - yi + half, L0, th0)
        xc, yc = p[0] + xi - half, p[1] + yi - half
        rc, dc = w.all_pix2world(xc, yc, 0)
        # offsets in arcsec, decomposed along/cross the motion
        cosd = np.cos(np.radians(d_mid))
        dra = (float(rc) - a_mid) * cosd * 3600
        ddec = (float(dc) - d_mid) * 3600
        vra = np.gradient(ra, j)[np.argmin(abs(j - tmid))] * cosd * 3600 / 86400   # arcsec/s
        vde = np.gradient(de, j)[np.argmin(abs(j - tmid))] * 3600 / 86400
        v = np.hypot(vra, vde)
        along = (dra * vra + ddec * vde) / v
        cross = (-dra * vde + ddec * vra) / v
        row = dict(obs=oid, exposure=det.split("__")[0], asteroid=f"({m['num']}) {m['name']}", ext=m["ext"],
                   t_start_utc=frame["t"], exptime=exp, rate_arcsec_s=round(v, 5),
                   fit=dict(x=round(xc, 3), y=round(yc, 3), L_px=round(p[2], 2), L_pred_px=round(L0, 2),
                            sigma_px=round(p[5], 3), ex=round(e[0], 3), ey=round(e[1], 3)),
                   d_along_arcsec=round(along, 4), d_cross_arcsec=round(cross, 4),
                   dt_mid_s=round(along / v, 2),
                   dt_err_s=round(float(np.hypot(e[0], e[1])) * 0.1 / v, 2),
                   trail_duration_s=round(p[2] * 0.1 / v, 1))
        log(json.dumps(row))
        results = [r for r in results if not (r["exposure"] == row["exposure"] and r["asteroid"] == row["asteroid"])]
        results.append(row)
        np.save(os.path.join(WORK, "look", f"trail_{oid}_{m['num']}{tag}.npy"), cut)
    save("timing.json", dict(note="dt_mid_s > 0: the asteroid is further along its track than predicted "
                                  "for start + EXPTIME/2, i.e. the true exposure midpoint is later.",
                             rows=results))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
