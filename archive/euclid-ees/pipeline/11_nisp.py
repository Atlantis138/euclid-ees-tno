"""S10: NISP Y, J, H forced photometry of recovered TNOs and motion candidates.

* Positions at each NISP frame's mid-exposure: known bodies from Horizons
  (observer 500@-680) plus their measured VIS O-C offset; motion candidates
  from a linear fit to their VIS stack positions.
* For each frame: locate the detector, cut a 41 px stamp (SCI and RMS layers)
  by HTTP range; background from a 6-15 px annulus (3-sigma clipped);
  aperture r = 1.5 px (0.45"), corrected to r = 6 px with a per-band
  correction measured on bright stars of one full detector.
* Units: SCI is in electrons per exposure (BUNIT); m_AB = ZPAB - 2.5 log10(F),
  ZPAB from each detector header. Sanity check: VIS - band colours of point
  sources on that detector.
* Per band, inverse-variance mean of the dithers.

usage: python3 euclid-ees/pipeline/11_nisp.py
Output: data/nisp.json
"""
import os
import pickle
import sys
import warnings

import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.spatial import cKDTree

from common import WORK, fits_index, get, load, log, s3_url, save, stack_epoch_jd

warnings.simplefilter("ignore", FITSFixedWarning)
R_AP, R_BIG, HALF = 1.5, 6.0, 20


def nir_index(oid, name):
    p = os.path.join(WORK, f"nir_{name[:40]}.idx.pkl")
    if os.path.exists(p):
        return pickle.load(open(p, "rb"))
    e = fits_index(s3_url(oid, name, "NIR"))
    idx = [(x["hdu"], x["header"].tostring(), x["hdr_start"], x["data_start"], x["data_bytes"]) for x in e]
    with open(p + ".tmp", "wb") as fh:     # atomic: an interrupted run never leaves a truncated index
        pickle.dump(idx, fh)
    os.replace(p + ".tmp", p)
    return idx


def rows(oid, name, q, y0, y1):
    h = fits.Header.fromstring(q[1])
    nx = h["NAXIS1"]
    bp = abs(h["BITPIX"]) // 8
    a = q[3] + y0 * nx * bp
    b = q[3] + y1 * nx * bp - 1
    raw = get(s3_url(oid, name, "NIR"), headers={"Range": f"bytes={a}-{b}"})
    return np.frombuffer(raw, ">f4" if h["BITPIX"] == -32 else ">i4").reshape(y1 - y0, nx).astype(float)


def locate(idx, ra, dec):
    for k, q in enumerate(idx):
        h = fits.Header.fromstring(q[1])
        if not str(h.get("EXTNAME", "")).endswith(".SCI"):
            continue
        w = WCS(h)
        x, y = w.all_world2pix(ra, dec, 0)
        if HALF < x < h["NAXIS1"] - HALF and HALF < y < h["NAXIS2"] - HALF:
            return k, h, float(x), float(y)
    return None


def apcor_band(oid, f, vis_cat):
    """Aperture correction r=1.5 -> 6 px from bright stars on one detector; also VIS-band colours."""
    idx = nir_index(oid, f["file"])
    for q in idx:
        h = fits.Header.fromstring(q[1])
        if str(h.get("EXTNAME", "")) == "DET22.SCI":
            break
    img = rows(oid, f["file"], q, 0, h["NAXIS2"])
    img = np.nan_to_num(img).astype(np.float32)
    bkg = sep.Background(img, bw=64, bh=64)
    sub = img - bkg.back()
    obj = sep.extract(sub, 5.0, err=bkg.globalrms, minarea=5)
    f1, e1, _ = sep.sum_circle(sub, obj["x"], obj["y"], R_AP, err=bkg.globalrms)
    f6, _, _ = sep.sum_circle(sub, obj["x"], obj["y"], R_BIG, err=bkg.globalrms)
    snr = f1 / e1
    good = (snr > 50) & (obj["peak"] < 3e4) & (obj["flag"] == 0)
    ratio = f6[good] / f1[good]
    ac = float(np.median(ratio))
    # VIS - band colours of point sources
    w = WCS(h)
    ra, de = w.all_pix2world(obj["x"], obj["y"], 0)
    pt = (vis_cat["fr"] < 1.3) & (vis_cat["flux"] / vis_cat["fluxerr"] > 50)
    tv = cKDTree(np.column_stack([vis_cat["ra_c"][pt] * np.cos(np.radians(de.mean())), vis_cat["dec_c"][pt]]))
    d, j = tv.query(np.column_stack([ra * np.cos(np.radians(de.mean())), de]), distance_upper_bound=0.3 / 3600)
    m = np.isfinite(d) & (snr > 30)
    mag = h["ZPAB"] - 2.5 * np.log10(np.clip(f1 * ac, 1e-9, None))
    col = vis_cat["mag"][pt][j[m]] - mag[m]
    return ac, float(np.median(col)) if m.sum() else None, int(m.sum()), int(good.sum())


def targets(phase1=False):
    """(label, obs, function t_jd -> (ra, dec)) for recovered known TNOs and motion candidates.
    phase1: known bodies from recover_all.json, tracks from phase1_tracks.json (unidentified tracks that
    survived vetting, phase1_vet.json)."""
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    K = {k["name"]: k for k in load("known.json")["objects"]}
    T = []
    for r in load("recover_all.json" if phase1 else "recover.json")["objects"]:
        off = r.get("offset_arcsec")
        if not off:
            continue
        k = K[r["name"]]
        for oid, s in r["stacks"].items():
            if not s.get("found"):
                continue
            nh = [h for h in k["hits"] if h["obs"] == oid and h["band"] != "VIS"]

            def pos(jd, nh=nh, off=off, s=s):
                hs = [h for h in nh if abs(h["jd"] - jd) < 2 / 86400]
                if not hs:
                    return None
                ra, de = hs[0]["ra"], hs[0]["dec"]
                return ra + off[0] / 3600 / np.cos(np.radians(de)), de + off[1] / 3600
            T.append((r["name"], oid, pos))
    if phase1:
        verdict = {r["name"]: r["verdict"] for r in load("phase1_vet.json")["tracks"]}
        cand = [(t["name"], t) for t in load("phase1_tracks.json")["tracks"]
                if not t.get("ident") and verdict.get(t["name"]) == "kept"]
    else:
        m = load("motion.json")
        cand = [(f"cand{n}", t) for n, t in enumerate(m["tier1"] + m["tier2"]) if not t.get("ident")]
    for label, t in cand:
        pts = []
        for d in t["dets"]:
            c = np.load(os.path.join(WORK, "cat", d["obs"] + ".npz"))
            pts.append((float(c["epoch_jd"][0]), float(c["ra_c"][d["i"]]), float(c["dec_c"][d["i"]])))
        pts = np.array(pts)
        pr = np.polyfit(pts[:, 0] - pts[0, 0], pts[:, 1], 1)
        pd = np.polyfit(pts[:, 0] - pts[0, 0], pts[:, 2], 1)
        for d in t["dets"]:
            def pos(jd, pr=pr, pd=pd, t0=pts[0, 0]):
                return float(np.polyval(pr, jd - t0)), float(np.polyval(pd, jd - t0))
            T.append((label, d["obs"], pos))
    return T, inv


def main(argv=()):
    import concurrent.futures as cf
    phase1 = "--phase1" in argv
    T, inv = targets(phase1)
    vis_cache, ac_cache = {}, {}
    out = {}
    # aperture correction per band from the first observation that has the band
    for label, oid, pos in T:
        for f in inv[oid]["nisp"]:
            band = f["band"]
            if band not in ac_cache:
                if oid not in vis_cache:          # only for the aperture correction (first use of a band)
                    vis_cache[oid] = dict(np.load(os.path.join(WORK, "cat", oid + ".npz")))
                ac_cache[band] = apcor_band(oid, f, vis_cache[oid])
                log("band", band, "apcor %.3f  median VIS-%s %.2f from %d stars (%d for apcor)" % (
                    ac_cache[band][0], band, ac_cache[band][1] or np.nan, ac_cache[band][2], ac_cache[band][3]))
    # header indexes of every NISP file needed, in parallel (the slow part: one per file, cached on disk)
    files = sorted({(oid, f["file"]) for _, oid, _ in T for f in inv[oid]["nisp"]})
    log(len(T), "target-observations;", len(files), "NISP files to index")
    with cf.ThreadPoolExecutor(int(os.environ.get("NISP_INDEX_THREADS", 48))) as ex:
        for n, _ in enumerate(ex.map(lambda a: nir_index(*a), files)):
            if n % 100 == 0:
                log("indexed", n, "of", len(files))

    def one(item):
        label, oid, pos = item
        return label, oid, measure(label, oid, pos, inv[oid], ac_cache)
    with cf.ThreadPoolExecutor(int(os.environ.get("NISP_MEASURE_THREADS", 24))) as ex:
        for label, oid, r in ex.map(one, T):
            out.setdefault(label, {})[oid] = r
            log(label, oid, {b: (v["mag"], v["snr"]) for b, v in r["combined"].items()})
    save("nisp_phase1.json" if phase1 else "nisp.json", dict(note="AB magnitudes; aperture 0.45\" corrected to 1.8\"; mag_limit_3sig = 3-sigma "
                                "upper limit of the combined measurement",
                           band_checks={b: dict(apcor=v[0], median_vis_minus_band=v[1], n_color_stars=v[2],
                                                n_apcor_stars=v[3]) for b, v in ac_cache.items()},
                           targets=out))


def measure(label, oid, pos, o, ac_cache):
    """Forced photometry of one target in every NISP frame of one observation; per-band combination."""
    meas = []
    for f in o["nisp"]:
        jd = f["mjd"] + 2400000.5 + f["exp"] / 2 / 86400
        p = pos(jd)
        if p is None:
            continue
        band = f["band"]
        idx = nir_index(oid, f["file"])
        loc = locate(idx, *p)
        if loc is None:
            meas.append(dict(band=band, jd=jd, status="off detector / gap"))
            continue
        k, h, x, y = loc
        yi, xi = int(round(y)), int(round(x))
        sci = rows(oid, f["file"], idx[k], yi - HALF, yi + HALF + 1)[:, xi - HALF:xi + HALF + 1]
        rms = rows(oid, f["file"], idx[k + 1], yi - HALF, yi + HALF + 1)[:, xi - HALF:xi + HALF + 1]
        cx, cy = x - (xi - HALF), y - (yi - HALF)
        yy, xx = np.mgrid[:sci.shape[0], :sci.shape[1]]
        r = np.hypot(xx - cx, yy - cy)
        ann = sci[(r > 6) & (r < 15) & np.isfinite(sci)]
        for _ in range(3):
            mu, sd = np.median(ann), 1.4826 * np.median(np.abs(ann - np.median(ann)))
            ann = ann[np.abs(ann - mu) < 3 * sd]
        bg, sd = float(np.median(ann)), float(1.4826 * np.median(np.abs(ann - np.median(ann))))
        img = np.ascontiguousarray(np.nan_to_num(sci - bg), dtype=np.float32)
        er = np.ascontiguousarray(np.nan_to_num(rms, nan=1e6), dtype=np.float32)
        fl, fe, _ = sep.sum_circle(img, [cx], [cy], R_AP, err=er, subpix=7)
        npx = np.pi * R_AP ** 2
        fe_bg = sd * np.sqrt(npx)       # empirical sky noise in the aperture
        ac = ac_cache[band][0]
        F, E = float(fl[0] * ac), float(max(fe[0], fe_bg) * ac)
        meas.append(dict(band=band, jd=round(jd, 6), det=h["EXTNAME"], flux_e=round(F, 2), err_e=round(E, 2),
                         snr=round(F / E, 2), zpab=round(float(h["ZPAB"]), 4)))
    return dict(per_frame=meas, combined=combine(meas))


def combine(meas):
    """Per band, inverse-variance mean of the frames. PHASE1_PLAN 7: frames more than 1 mag from the band's
    median frame flux are dropped (blends, cosmic rays, persistence), when the median is a detection
    (median flux > 2 x median error) and the band has >= 3 frames."""
    res = {}
    for band in ("Y", "J", "H"):
        ms = [q for q in meas if q["band"] == band and "flux_e" in q]
        if not ms:
            continue
        n_all = len(ms)
        if len(ms) >= 3:
            fl = np.array([q["flux_e"] for q in ms])
            med, mede = float(np.median(fl)), float(np.median([q["err_e"] for q in ms]))
            if med > 2 * mede:
                ms = [q for q in ms if med / 2.512 <= q["flux_e"] <= med * 2.512]
        w = np.array([1 / q["err_e"] ** 2 for q in ms])
        F = float((w * [q["flux_e"] for q in ms]).sum() / w.sum())
        E = float(1 / np.sqrt(w.sum()))
        zp = float(np.mean([q["zpab"] for q in ms]))
        res[band] = dict(n=len(ms), n_rejected=n_all - len(ms), snr=round(F / E, 2),
                         mag=round(zp - 2.5 * np.log10(F), 3) if F > 0 else None,
                         magerr=round(1.0857 * E / F, 3) if F > 0 else None,
                         mag_limit_3sig=round(zp - 2.5 * np.log10(3 * E), 3))
    return res


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
