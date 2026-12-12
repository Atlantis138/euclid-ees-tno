"""Static-sky control from Legacy Surveys DR10 residual coadds (image minus Tractor model).

At each DES target position: Gaussian matched-filter flux (FWHM from the coadd's stars) in the ls-dr10-resid
cutout, converted to total flux with a factor calibrated on PSF-type LS sources in the ls-dr10 image cutout;
noise from random positions in the residual cutout. A significant flux means an uncatalogued static source
that the DES measurement (which subtracts only catalogued sources) would include. P1-574 itself contributes
roughly F/N_exp of its flux to the coadd at each DES position (N_exp ~ 10 per band).

usage: python3 static_ls.py --targets results/positions_des.json --work $WORK/phot --out results/static_ls.json
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import requests
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).parent))
import forced as F

URL = "https://www.legacysurvey.org/viewer/fits-cutout"
PIX = 0.262
N = 401


def cutout(work, ra, dec, layer):
    p = work / "lscut" / f"{layer}_{ra:.6f}_{dec:.6f}.fits"
    p.parent.mkdir(parents=True, exist_ok=True)
    if not p.exists():
        for k in range(6):
            try:
                r = requests.get(URL, params=dict(ra=ra, dec=dec, layer=layer, pixscale=PIX, size=N, bands="gri"), timeout=120)
                r.raise_for_status()
                p.write_bytes(r.content)
                break
            except requests.RequestException as ex:
                print("retry", k, ex, flush=True)
                time.sleep(5 * (k + 1))
    return fits.getdata(p)


def gflux(im, x, y, sig, H=6):
    xi, yi = int(round(x)), int(round(y))
    yy, xx = np.mgrid[yi - H:yi + H + 1, xi - H:xi + H + 1]
    P = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sig ** 2))
    D = im[yi - H:yi + H + 1, xi - H:xi + H + 1]
    A = np.c_[P.ravel(), np.ones(P.size)]
    c, *_ = np.linalg.lstsq(A, D.ravel(), rcond=None)
    return c[0] * 2 * np.pi * sig ** 2


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--targets", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    T = json.loads(a.targets.read_text())["targets"]
    ls = F.LSCat(a.work)
    rng = np.random.default_rng(20261219)
    out = {}
    for t in T:
        ra, dec = t["radec_deg"]
        bi = "gri".index(t["band"])
        img = cutout(a.work, ra, dec, "ls-dr10")[bi]
        res = cutout(a.work, ra, dec, "ls-dr10-resid")[bi]
        c = (N - 1) / 2
        # calibration on PSF-type stars in the image cutout (TAN projection centred on the target)
        cat = ls.box(ra - 0.04, ra + 0.04, dec - 0.04, dec + 0.04)
        dx = (cat["ra"] - ra) * np.cos(np.radians(dec)) * 3600 / PIX
        dy = (cat["dec"] - dec) * 3600 / PIX
        mag = 22.5 - 2.5 * np.log10(np.clip(cat[t["band"]], 1e-9, None))
        st = cat["psf"] & (mag > 17.5) & (mag < 23.0) & (np.abs(dx) < c - 10) & (np.abs(dy) < c - 10)
        # x increases to the east in the viewer cutouts? the viewer uses RA increasing to the left
        best = None
        for sgn in (-1, 1):
            for sig in np.arange(1.2, 3.2, 0.1):
                r = [gflux(img, c + sgn * x, c + y, sig) / f for x, y, f in zip(dx[st], dy[st], cat[t["band"]][st])]
                if len(r) < 3:
                    continue
                q = (np.std(r) / abs(np.median(r)), sgn, sig, float(np.median(r)), len(r))
                best = q if best is None or q[0] < best[0] else best
        if best is None:
            out[t["exposure"]] = dict(status="no calibration stars")
            continue
        _, sgn, sig, ratio, nst = best
        f0 = gflux(res, c, c, sig) / ratio
        bl = []
        for _ in range(300):
            x, y = rng.uniform(15, N - 15, 2)
            if np.hypot(x - c, y - c) < 10:
                continue
            bl.append(gflux(res, x, y, sig) / ratio)
        bl = np.array(bl)
        med = float(np.median(bl)); s = float(1.4826 * np.median(np.abs(bl - med)))
        out[t["exposure"]] = dict(band=t["band"], static_flux_nmgy=float(f0 - med), sigma_nmgy=s, snr=float((f0 - med) / s),
                                  gauss_sigma_px=float(sig), calib_ratio=ratio, n_calib_stars=nst, x_sign=sgn)
        print(t["exposure"], t["band"], "static %.3f +- %.3f (S/N %.1f)" % (f0 - med, s, (f0 - med) / s), "calib", round(ratio, 3), nst, flush=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
