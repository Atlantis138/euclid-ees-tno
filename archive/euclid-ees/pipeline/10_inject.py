"""S8: depth and position precision from injected point sources.

* Empirical stack PSF: median of ~200 bright, unsaturated, isolated stars of
  the stack, each shifted to a common centre (Fourier shift), normalised.
* Injection: NTILE random 4096 px tiles; in each, NINJ point sources with
  VIS 22.0-27.0 AB (uniform), at random sub-pixel positions at least 2"
  from any catalogued source; then the very same extraction as S5.
* Recovered = a detection within 0.3" with S/N >= 5 and the same cuts S9 uses
  (flag <= 1, fr < 1.45). Position error = measured - injected.
Every injected source not recovered gets a reason (no detection; detected but
cut by S/N, flag or fr; blended).

usage: python3 euclid-ees/pipeline/10_inject.py OBS
Output: data/inject_OBS.json
"""
import importlib
import os
import shutil
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import FITSFixedWarning
from scipy.ndimage import fourier_shift
from scipy.spatial import cKDTree

from common import WORK, load, log, save

warnings.simplefilter("ignore", FITSFixedWarning)
X = importlib.import_module("04_extract")
NTILE, NINJ, HALF = 8, 400, 15
ZP = 23.9


def empirical_psf(img, cat):
    snr = cat["flux"] / cat["fluxerr"]
    sel = (snr > 150) & (cat["peak"] < 20) & (cat["flag"] == 0) & (cat["fr"] < 1.3) & (cat["wrel"] > 0.8)
    xy = np.column_stack([cat["x"], cat["y"]])
    tree = cKDTree(xy)
    nn = np.array([len(tree.query_ball_point(p, 40)) for p in xy[sel]])
    idx = np.where(sel)[0][nn == 1][:400]
    stamps = []
    for i in idx:
        x, y = cat["x"][i], cat["y"][i]
        xi, yi = int(round(x)), int(round(y))
        s = np.array(img[yi - HALF:yi + HALF + 1, xi - HALF:xi + HALF + 1], dtype=float)
        if s.shape != (2 * HALF + 1, 2 * HALF + 1) or not np.isfinite(s).all():
            continue
        s -= np.median(np.concatenate([s[0], s[-1], s[:, 0], s[:, -1]]))
        s = np.real(np.fft.ifft2(fourier_shift(np.fft.fft2(s), (yi - y, xi - x))))
        stamps.append(s / s.sum())
    psf = np.median(stamps, axis=0)
    psf /= psf.sum()
    return psf, len(stamps)


def place(img, psf, x, y, flux):
    xi, yi = int(np.floor(x)), int(np.floor(y))
    s = np.real(np.fft.ifft2(fourier_shift(np.fft.fft2(psf), (y - yi, x - xi)))) * flux
    img[yi - HALF:yi + HALF + 1, xi - HALF:xi + HALF + 1] += s


def main(argv):
    oid = argv[0]
    d = os.path.join(WORK, "stk", oid)
    img_all = fits.open(os.path.join(d, "STK.fits"), memmap=True)[0].data
    wgt_all = fits.open(os.path.join(d, "WGT.fits"), memmap=True)[0].data
    cat = dict(np.load(os.path.join(WORK, "cat", oid + ".npz")))
    apcor = load(f"extract_{oid}.json")["apcor"]
    psf, nst = empirical_psf(img_all, cat)
    np.save(os.path.join(WORK, f"psf_emp_{oid}.npy"), psf)
    log("empirical PSF from", nst, "stars")
    kern = X.kernel(X.psf_model(oid))
    tree = cKDTree(np.column_stack([cat["x"], cat["y"]]))
    rng = np.random.default_rng(7)
    ny, nx = img_all.shape
    rows = []
    T = X.TILE + 2 * X.PAD
    for t in range(NTILE):
        for _ in range(100):
            y0, x0 = rng.integers(2000, ny - T - 2000), rng.integers(2000, nx - T - 2000)
            w = np.array(wgt_all[y0:y0 + T, x0:x0 + T])
            if (w > 0).mean() > 0.97:
                break
        img = np.array(img_all[y0:y0 + T, x0:x0 + T], dtype=np.float32)
        inj = []
        while len(inj) < NINJ:
            x = rng.uniform(X.PAD + 30, T - X.PAD - 30)
            y = rng.uniform(X.PAD + 30, T - X.PAD - 30)
            if tree.query_ball_point([x + x0, y + y0], 20) or w[int(y), int(x)] <= 0:
                continue
            if any(np.hypot(x - a, y - b) < 40 for a, b, _ in inj):
                continue
            m = rng.uniform(22.0, 27.0)
            inj.append((x, y, m))
        for x, y, m in inj:
            place(img, psf, x, y, 10 ** (-0.4 * (m - ZP)))
        fake = f"inj_{oid}_{t}"
        fd = os.path.join(WORK, "stk", fake)
        os.makedirs(fd, exist_ok=True)
        fits.writeto(os.path.join(fd, "STK.fits"), img, overwrite=True)
        fits.writeto(os.path.join(fd, "WGT.fits"), w.astype(np.float32), overwrite=True)
        r = X.tile_job((fake, 0, T, 0, T, (X.PAD, T - X.PAD, X.PAD, T - X.PAD), kern))
        shutil.rmtree(fd)
        det = np.column_stack([r["x"], r["y"]])
        dt = cKDTree(det)
        flux = r["flux"] * apcor
        snr = r["flux"] / r["fluxerr"]
        for x, y, m in inj:
            dd, j = dt.query([x, y])
            row = dict(tile=t, mag=round(m, 3), x=round(x + x0, 2), y=round(y + y0, 2))
            if dd > 3:
                # merged into a neighbour: the nearest detection is large and its isophote covers us
                big = r["npix"][j] > 60 and dd < 3 * np.sqrt(r["a"][j] * r["b"][j]) * 3
                row.update(found=False, reason="blended into a neighbour" if big else "no detection",
                           nearest_px=round(float(dd), 1), nearest_npix=int(r["npix"][j]))
            else:
                ok = snr[j] >= 5 and r["flag"][j] <= 1 and r["fr"][j] < 1.45 and r["wrel"][j] > 0.5
                row.update(found=bool(ok), dx_mas=round(float(r["x"][j] - x) * 100, 1),
                           dy_mas=round(float(r["y"][j] - y) * 100, 1), snr=round(float(snr[j]), 2),
                           mag_meas=round(float(ZP - 2.5 * np.log10(max(flux[j], 1e-9))), 3),
                           fr=round(float(r["fr"][j]), 3), flag=int(r["flag"][j]))
                if not ok:
                    row["reason"] = ("S/N < 5" if snr[j] < 5 else "flag" if r["flag"][j] > 1 else
                                     "not point-like (fr)" if r["fr"][j] >= 1.45 else "low coverage")
            rows.append(row)
        log("tile", t, "done", sum(1 for q in rows if q["tile"] == t and q["found"]), "/", NINJ)
    mags = np.array([q["mag"] for q in rows])
    found = np.array([q["found"] for q in rows])
    bins = np.arange(22.0, 27.01, 0.25)
    comp = []
    for a, b in zip(bins[:-1], bins[1:]):
        k = (mags >= a) & (mags < b)
        e = [q for q in rows if a <= q["mag"] < b and q["found"]]
        comp.append(dict(mag=round((a + b) / 2, 3), n=int(k.sum()), frac=round(float(found[k].mean()), 3),
                         pos_sigma_mas=round(float(np.sqrt(np.mean([q["dx_mas"] ** 2 + q["dy_mas"] ** 2
                                                                    for q in e]) / 2)), 1) if len(e) > 5 else None,
                         median_snr=round(float(np.median([q["snr"] for q in e])), 1) if e else None))
    # 50% completeness by linear interpolation on the falling side
    f = np.array([c["frac"] for c in comp])
    mm = np.array([c["mag"] for c in comp])
    m50 = None
    for i in range(len(f) - 1):
        if f[i] >= 0.5 > f[i + 1]:
            m50 = float(mm[i] + (f[i] - 0.5) / (f[i] - f[i + 1]) * (mm[i + 1] - mm[i]))
    reasons = {}
    for q in rows:
        if not q["found"]:
            reasons[q["reason"]] = reasons.get(q["reason"], 0) + 1
    save(f"inject_{oid}.json", dict(obs=oid, n=len(rows), rows=rows, m50=round(m50, 3) if m50 else None,
                                    completeness=comp, lost_reasons=reasons, psf_stars=nst,
                                    plateau=round(float(found[mags < 24.5].mean()), 4)))
    log("m50 =", m50, "plateau", found[mags < 24.5].mean(), reasons)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
