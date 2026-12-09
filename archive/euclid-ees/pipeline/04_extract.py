"""S5: source extraction on a VIS stack (one SWarp mosaic per observation).

Tiles of 4096 px with 128 px overlap; SEP background + detection on the
inverse-variance weight map (WGT); windowed centroids; 3 px-radius aperture
photometry corrected to total with the observation's PSF model; shape
parameters. Pixel units: MAGZEROP = 23.9, i.e. microJansky (AB).

usage: python3 euclid-ees/pipeline/04_extract.py OBS [--keep-images]
Output: work/cat/OBS.npz (+ data/extract_OBS.json summary). Deletes STK/WGT
afterwards unless --keep-images.
"""
import json
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

from common import WORK, DATA, load, save, log

warnings.simplefilter("ignore", FITSFixedWarning)
TILE, PAD = 4096, 128
THRESH, MINAREA = 1.5, 4
RAP = 3.0                 # aperture radius, px (0.3")
ZP = 23.9


def psf_model(oid):
    """The PSF file is a 9x9 grid of 21x21 stamps over the field; take the central one."""
    g = fits.getdata(os.path.join(WORK, "stk", oid, "PSF.fits")).astype(float)
    p = g[84:105, 84:105].copy()
    p /= p.sum()
    return p


RBIG = 12.0               # "total" aperture radius, px (1.2"); apcor = median f(RBIG)/f(RAP) of bright stars


def psf_fwhm(psf):
    n = psf.shape[0]
    c = (n - 1) / 2
    yy, xx = np.mgrid[:n, :n]
    r = np.hypot(xx - c, yy - c)
    return float(2 * np.sqrt((psf * r ** 2).sum() / psf.sum() / 2) * 1.1774)  # Gaussian-equivalent


def kernel(psf, half=4):
    c = psf.shape[0] // 2
    k = psf[c - half:c + half + 1, c - half:c + half + 1]
    return np.ascontiguousarray(k / k.sum(), dtype=np.float32)


def tile_job(args):
    oid, y0, y1, x0, x1, core, kern = args
    d = os.path.join(WORK, "stk", oid)
    img = np.array(fits.open(os.path.join(d, "STK.fits"), memmap=True)[0].data[y0:y1, x0:x1], dtype=np.float32)
    wgt = np.array(fits.open(os.path.join(d, "WGT.fits"), memmap=True)[0].data[y0:y1, x0:x1], dtype=np.float32)
    good = (wgt > 0) & np.isfinite(img)
    if good.sum() < 1000:
        return None
    mask = ~good
    img[mask] = 0
    err = np.where(good, 1 / np.sqrt(np.where(good, wgt, 1)), np.inf).astype(np.float32)
    bkg = sep.Background(img, mask=mask, bw=128, bh=128, fw=3, fh=3)
    sub = img - bkg.back()
    sub[mask] = 0
    sep.set_extract_pixstack(5_000_000)
    sep.set_sub_object_limit(4096)
    try:
        obj, seg = sep.extract(sub, THRESH, err=err, mask=mask, minarea=MINAREA, filter_kernel=kern,
                               deblend_cont=0.005, segmentation_map=True)
    except Exception as e:  # noqa: BLE001
        return dict(error=str(e), y0=y0, x0=x0)
    if len(obj) == 0:
        return None
    x, y = obj["x"], obj["y"]
    cy0, cy1, cx0, cx1 = core
    keep = (x + x0 >= cx0) & (x + x0 < cx1) & (y + y0 >= cy0) & (y + y0 < cy1)
    obj = obj[keep]
    x, y = obj["x"], obj["y"]
    sig = 0.7                                         # ~ FWHM 1.65 px / 2.355
    xw, yw, wflag = sep.winpos(sub, x, y, np.full(len(x), sig), mask=mask)
    bad = ~np.isfinite(xw) | (np.hypot(xw - x, yw - y) > 2)
    xw[bad], yw[bad] = x[bad], y[bad]
    f, fe, fflag = sep.sum_circle(sub, xw, yw, RAP, err=err, mask=mask, subpix=5)
    fb, _, _ = sep.sum_circle(sub, xw, yw, RBIG, err=err, mask=mask, subpix=5)
    fr, frflag = sep.flux_radius(sub, xw, yw, np.full(len(x), 6.0), 0.5, normflux=f, subpix=5)
    # coverage: weight at the centroid relative to the tile median of good weights
    iy = np.clip(np.round(yw).astype(int), 0, img.shape[0] - 1)
    ix = np.clip(np.round(xw).astype(int), 0, img.shape[1] - 1)
    wrel = wgt[iy, ix] / np.median(wgt[good])
    rms = bkg.globalrms
    return dict(x=xw + x0, y=yw + y0, xi=x + x0, yi=y + y0, flux=f, fluxerr=fe, fbig=fb,
                peak=obj["peak"], npix=obj["npix"], a=obj["a"], b=obj["b"], theta=obj["theta"],
                errx2=obj["errx2"], erry2=obj["erry2"], errxy=obj["errxy"],
                fr=fr, flag=obj["flag"] | fflag | wflag.astype(obj["flag"].dtype), wrel=wrel,
                cflux=obj["cflux"], rms=np.full(len(xw), rms, np.float32))


def save_stamps(oid, w, hdr):
    """Cut stamps around every known distant body predicted in this observation (kept after
    the images are deleted), centred on the prediction at the stack's effective epoch."""
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    o = inv[oid]
    t = np.array([f["mjd"] + f["exp"] / 2 / 86400 for f in o["vis"]])
    teff = float(np.average(t, weights=[f["exp"] for f in o["vis"]])) + 2400000.5
    d = os.path.join(WORK, "stk", oid)
    img = fits.open(os.path.join(d, "STK.fits"), memmap=True)[0].data
    wgt = fits.open(os.path.join(d, "WGT.fits"), memmap=True)[0].data
    sd = os.path.join(WORK, "stamps")
    os.makedirs(sd, exist_ok=True)
    for k in load("known.json")["objects"]:
        hs = [x for x in k.get("hits", []) if x["obs"] == oid and x["band"] == "VIS"]
        if not hs:
            continue
        jd = np.array([x["jd"] for x in hs])
        ra = float(np.interp(teff, jd, [x["ra"] for x in hs]))
        de = float(np.interp(teff, jd, [x["dec"] for x in hs]))
        x, y = w.all_world2pix(ra, de, 0)
        half = int(min(300, max(100, 1.5 * (k.get("unc3_arcsec") or 10) / 0.1)))
        xi, yi = int(round(float(x))), int(round(float(y)))
        y0, y1, x0, x1 = yi - half, yi + half + 1, xi - half, xi + half + 1
        if y1 <= 0 or x1 <= 0 or y0 >= img.shape[0] or x0 >= img.shape[1]:
            continue
        cy0, cx0 = max(0, y0), max(0, x0)
        cut = np.full((2 * half + 1, 2 * half + 1), np.nan, np.float32)
        cw = np.zeros_like(cut)
        cut[cy0 - y0:min(y1, img.shape[0]) - y0, cx0 - x0:min(x1, img.shape[1]) - x0] = \
            img[cy0:min(y1, img.shape[0]), cx0:min(x1, img.shape[1])]
        cw[cy0 - y0:min(y1, img.shape[0]) - y0, cx0 - x0:min(x1, img.shape[1]) - x0] = \
            wgt[cy0:min(y1, img.shape[0]), cx0:min(x1, img.shape[1])]
        np.savez_compressed(os.path.join(sd, f"{oid}_{k['name'].replace(' ', '_')}.npz"), img=cut, wgt=cw,
                            x0=x0, y0=y0, xpred=float(x), ypred=float(y), ra=ra, dec=de, jd=teff,
                            wcs=w.to_header(relax=True).tostring())


def main(argv):
    oid = argv[0]
    keep_images = "--keep-images" in argv
    d = os.path.join(WORK, "stk", oid)
    out = os.path.join(WORK, "cat", oid + ".npz")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if os.path.exists(os.path.join(d, "extracted")) and os.path.exists(out):
        log(oid, "already extracted")
        return
    t0 = time.time()
    hdr = fits.getheader(os.path.join(d, "STK.fits"))
    ny, nx = hdr["NAXIS2"], hdr["NAXIS1"]
    psf = psf_model(oid)
    fwhm = psf_fwhm(psf)
    kern = kernel(psf)
    jobs = []
    for y in range(0, ny, TILE):
        for x in range(0, nx, TILE):
            core = (y, min(y + TILE, ny), x, min(x + TILE, nx))
            jobs.append((oid, max(0, y - PAD), min(ny, y + TILE + PAD), max(0, x - PAD), min(nx, x + TILE + PAD),
                         core, kern))
    parts = []
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(tile_job, jobs):
            if r is None:
                continue
            if "error" in r:
                log("tile error", r)
                continue
            parts.append(r)
    cat = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    snr = cat["flux"] / cat["fluxerr"]
    star = (snr > 100) & (cat["flag"] == 0) & (cat["fr"] < 1.6) & (cat["peak"] < 30) & (cat["wrel"] > 0.7)
    ratio = cat["fbig"][star] / cat["flux"][star]
    apcor = float(np.median(ratio))
    cat["flux"] = cat["flux"] * apcor
    cat["fluxerr"] = cat["fluxerr"] * apcor
    w = WCS(hdr)
    ra, dec = w.all_pix2world(cat["x"], cat["y"], 0)
    cat["ra"], cat["dec"] = ra, dec
    with np.errstate(divide="ignore", invalid="ignore"):
        cat["mag"] = ZP - 2.5 * np.log10(cat["flux"])
        cat["magerr"] = 1.0857 * cat["fluxerr"] / cat["flux"]
    np.savez_compressed(out, **cat)
    snr = cat["flux"] / cat["fluxerr"]
    summ = dict(obs=oid, n=int(len(ra)), n_snr5=int((snr >= 5).sum()), n_snr10=int((snr >= 10).sum()),
                apcor=round(apcor, 4), apcor_nstars=int(star.sum()),
                apcor_scatter=round(float(1.4826 * np.median(abs(ratio - apcor))), 4),
                psf_model_fwhm_px=round(fwhm, 3), fr_median_stars=round(float(np.median(cat["fr"][star])), 3),
                median_rms=float(np.median(cat["rms"])),
                mag_at_snr5=float(np.nanmedian(cat["mag"][(snr > 4.5) & (snr < 5.5)])),
                mag_at_snr10=float(np.nanmedian(cat["mag"][(snr > 9) & (snr < 11)])),
                seconds=round(time.time() - t0, 1))
    save(f"extract_{oid}.json", summ)
    open(os.path.join(d, "extracted"), "w").close()
    log(json.dumps(summ))
    save_stamps(oid, w, hdr)
    if not keep_images:
        for f in ("STK.fits", "WGT.fits"):
            p = os.path.join(d, f)
            if os.path.exists(p):
                os.remove(p)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
