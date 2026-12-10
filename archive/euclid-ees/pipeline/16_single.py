"""Phase 1, P5: single-exposure astrometry of moving objects (PHASE1_PLAN.md section 7).

For each track, every VIS exposure (DET file, 144 quadrants) of every observation in which the track
was detected is used:
  1. the quadrant holding the predicted position is found from its SCI header (the DET layout is fixed:
     primary header 17280 bytes, then per HDU an 8640-byte header and 2048 x 2066 x 4 bytes of data);
  2. a 40" box of SCI, RMS and FLG rows is read with range requests;
  3. windowed centroids (as in 04_extract) of the target and of compact stack-catalogue sources with
     S/N > 20 in the box; the stack positions (Gaia-tied, ra_c/dec_c) define a local affine correction
     of the quadrant WCS, so the target is measured relative to the stack reference frame;
  4. time = exposure start + EXPTIME/2 + 9.3 s.
The track is refitted with the observer-acceleration model (08_motion.fit_track); points > 4 sigma are
dropped iteratively. Errors: sigma = sqrt((A1/snr)^2 + B1^2) per coordinate, A1 and B1 calibrated on the
reference sources (they are re-measured in every exposure).

usage: python3 euclid-ees/pipeline/16_single.py --phase0-known      (validation on phase-0 known TNOs)
       python3 euclid-ees/pipeline/16_single.py --tracks FILE.json [--maxmag 25.5]
Output: data/single_<tag>.json
"""
import concurrent.futures as cf
import importlib
import json
import os
import pickle
import sys
import warnings

import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

from common import DATA, WORK, frame_mid_jd, get, load, log, s3_url, save

warnings.simplefilter("ignore", FITSFixedWarning)
warnings.simplefilter("ignore", RuntimeWarning)
M = importlib.import_module("08_motion")
HDR0, HDRX, NX, NY = 17280, 8640, 2048, 2066
STRIDE = HDRX + (NX * NY * 4 + 2879) // 2880 * 2880     # data padded to 2880-byte blocks = 16934400
HALF = 300                      # px: 60" box (enough compact reference sources at high galactic latitude)
OBJ_BIT = 1 << 24               # FLG bit 24 marks source footprints (object mask), not defects; every other bit is bad
                                # (bit 0+4 = cosmic ray: matches COSMICPC; 1 hot; 18 and 23 extended defect regions)
HD = os.path.join(WORK, "dethdr")
os.makedirs(HD, exist_ok=True)


def hdu_offsets(h):
    """(header_start, data_start) of HDU number h >= 1."""
    hs = HDR0 + (h - 1) * STRIDE
    return hs, hs + HDRX


def sci_headers(oid, name):
    p = os.path.join(HD, name[:40] + ".pkl")
    if os.path.exists(p):
        return pickle.load(open(p, "rb"))
    url = s3_url(oid, name, "VIS_QUAD")

    def one(h):
        hs, _ = hdu_offsets(h)
        raw = get(url, headers={"Range": f"bytes={hs}-{hs + HDRX - 1}"}).decode("ascii", "replace")
        hdr = fits.Header.fromstring(raw)
        if not str(hdr.get("EXTNAME", "")).endswith(".SCI") or hdr.get("NAXIS1") != NX:
            raise RuntimeError(f"unexpected HDU layout in {name} at HDU {h}: {hdr.get('EXTNAME')}")
        return h, raw
    with cf.ThreadPoolExecutor(16) as ex:
        out = list(ex.map(one, range(1, 433, 3)))
    pickle.dump(out, open(p, "wb"))
    return out


_wcs_cache = {}


def quad_wcs(name, h, raw):
    k = (name, h)
    if k not in _wcs_cache:
        hdr = fits.Header.fromstring(raw)
        _wcs_cache[k] = (WCS(hdr), float(hdr["CRVAL1"]), float(hdr["CRVAL2"]))
    return _wcs_cache[k]


def locate(oid, name, ra, dec):
    """(hdu, wcs, x, y) of the quadrant containing (ra, dec), at least 25 px inside; else None."""
    best = None
    for h, raw in sci_headers(oid, name):
        w, c1, c2 = quad_wcs(name, h, raw)
        if abs(c2 - dec) > 0.1 or abs((c1 - ra) * np.cos(np.radians(dec))) > 0.1:
            continue
        x, y = w.all_world2pix(ra, dec, 0)
        x, y = float(x), float(y)
        m = min(x, y, NX - 1 - x, NY - 1 - y)
        if m > 25 and (best is None or m > best[0]):
            best = (m, h, w, x, y)
    return None if best is None else best[1:]


def read_box(oid, name, h, x, y):
    url = s3_url(oid, name, "VIS_QUAD")
    y0, y1 = max(0, int(y) - HALF), min(NY, int(y) + HALF + 1)
    x0, x1 = max(0, int(x) - HALF), min(NX, int(x) + HALF + 1)
    out = []
    for k, dt in ((0, ">f4"), (1, ">f4"), (2, ">i4")):
        _, ds = hdu_offsets(h + k)
        a, b = ds + y0 * NX * 4, ds + y1 * NX * 4 - 1
        raw = np.frombuffer(get(url, headers={"Range": f"bytes={a}-{b}"}), dt).reshape(y1 - y0, NX)
        out.append(raw[:, x0:x1].astype(np.float32 if k < 2 else np.int32))
    return out[0], out[1], out[2], x0, y0


def measure(img, rms, flg, xs, ys):
    """Windowed centroids, 3-px aperture flux and S/N at (xs, ys) (box pixel coordinates)."""
    bad = ((flg & ~OBJ_BIT) != 0) | ~np.isfinite(img) | (rms <= 0) | ~np.isfinite(rms)
    im = np.where(bad, 0, img).astype(np.float32)
    er = np.where(bad, 1e30, rms).astype(np.float32)
    bkg = sep.Background(im, mask=bad, bw=64, bh=64, fw=3, fh=3)
    sub = (im - bkg.back()).astype(np.float32)
    sub[bad] = 0
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    xw, yw, wf = sep.winpos(sub, xs, ys, np.full(len(xs), 0.7), mask=bad)
    f, fe, ff = sep.sum_circle(sub, xw, yw, 3.0, err=er, mask=bad, subpix=5)
    nbad = np.array([bad[max(0, int(round(b)) - 2):int(round(b)) + 3, max(0, int(round(a)) - 2):int(round(a)) + 3].sum()
                     if np.isfinite(a) and np.isfinite(b) else 99 for a, b in zip(xw, yw)])
    return xw, yw, f / fe, nbad


def local_xy(ra, dec, ra0, dec0):
    return M.local(np.asarray(ra), np.asarray(dec), ra0, dec0)


def frame_point(oid, f, ra_p, de_p, cat):
    """Measure the target near its predicted position (ra_p, de_p) in one exposure."""
    loc = locate(oid, f["file"], ra_p, de_p)
    if loc is None:
        return dict(status="off detector")
    h, w, x, y = loc
    img, rms, flg, x0, y0 = read_box(oid, f["file"], h, x, y)
    # reference sources from the stack catalogue
    rr, dd = cat["ra_c"], cat["dec_c"]
    near = (np.abs(dd - de_p) < 0.009) & (np.abs((rr - ra_p) * np.cos(np.radians(de_p))) < 0.009)
    snr = cat["flux"] / cat["fluxerr"]
    ref = near & (snr > 15) & (cat["fr"] < 2.5) & (cat["flag"] <= 1)
    ri = np.where(ref)[0]
    rx, ry = w.all_world2pix(rr[ri], dd[ri], 0)
    rx, ry = rx - x0, ry - y0
    inb = (rx > 8) & (ry > 8) & (rx < img.shape[1] - 9) & (ry < img.shape[0] - 9)
    ri, rx, ry = ri[inb], rx[inb], ry[inb]
    # drop references within 1.2" of the target (the target itself may be in the catalogue)
    tx, ty = x - x0, y - y0
    far = np.hypot(rx - tx, ry - ty) > 12
    ri, rx, ry = ri[far], rx[far], ry[far]
    if len(ri) < 6:
        return dict(status=f"only {len(ri)} reference sources")
    mx, my, msn, mb = measure(img, rms, flg, np.r_[tx, rx], np.r_[ty, ry])
    # reference residuals on the sky (arcsec, local tangent plane about the prediction)
    ra_m, de_m = w.all_pix2world(mx + x0, my + y0, 0)
    ex, ey = local_xy(ra_m[1:], de_m[1:], ra_p, de_p)
    sx, sy = local_xy(rr[ri], dd[ri], ra_p, de_p)
    dx, dy = ex - sx, ey - sy
    ok = (mb[1:] == 0) & np.isfinite(dx) & np.isfinite(dy) & (msn[1:] > 8)
    for _ in range(3):
        if ok.sum() < 6:
            return dict(status=f"only {int(ok.sum())} usable references")
        A = np.column_stack([np.ones(ok.sum()), sx[ok], sy[ok]])
        cx, *_ = np.linalg.lstsq(A, dx[ok], rcond=None)
        cy, *_ = np.linalg.lstsq(A, dy[ok], rcond=None)
        rxr = dx - (cx[0] + cx[1] * sx + cx[2] * sy)
        ryr = dy - (cy[0] + cy[1] * sx + cy[2] * sy)
        s = 1.4826 * np.median(np.abs(np.r_[rxr[ok], ryr[ok]]))
        new = ok & (np.hypot(rxr, ryr) < max(5 * s, 0.02))
        if new.sum() == ok.sum():
            break
        ok = new
    tx_s, ty_s = local_xy(ra_m[0], de_m[0], ra_p, de_p)
    corr_x = cx[0] + cx[1] * tx_s + cx[2] * ty_s
    corr_y = cy[0] + cy[1] * tx_s + cy[2] * ty_s
    gx, gy = float(tx_s - corr_x), float(ty_s - corr_y)          # target offset from prediction, Gaia frame
    # back to sky
    ra_t = ra_p + gx / 3600 / np.cos(np.radians(de_p))
    de_t = de_p + gy / 3600
    return dict(status="ok", jd=frame_mid_jd(f), exp=f["exp"], ra=float(ra_t), dec=float(de_t),
                snr=float(msn[0]), nbad=int(mb[0]), off_pred=round(float(np.hypot(gx, gy)), 4),
                nref=int(ok.sum()), ref_rms=round(float(s), 4),
                ref_snr=[round(float(v), 1) for v in msn[1:][ok]],
                ref_res=[[round(float(a), 4), round(float(b), 4)] for a, b in zip(rxr[ok], ryr[ok])])


def predict_fn(pts_sky, acc):
    """pts_sky: [(jd, ra, dec)] from the stacks. Returns f(jd) -> (ra, dec) from a quadratic (accel) fit."""
    jd0, ra0, de0 = pts_sky[0]
    t = np.array([(p[0] - jd0) * 24 for p in pts_sky])
    x, y = local_xy([p[1] for p in pts_sky], [p[2] for p in pts_sky], ra0, de0)
    A = np.column_stack([np.ones_like(t), t])
    cxv, *_ = np.linalg.lstsq(A, x, rcond=None)
    cyv, *_ = np.linalg.lstsq(A, y, rcond=None)

    def f(jd):
        tt = (jd - jd0) * 24
        px = cxv[0] + cxv[1] * tt
        py = cyv[0] + cyv[1] * tt
        return ra0 + px / 3600 / np.cos(np.radians(de0)), de0 + py / 3600
    return f


def run_track(name, dets, inv):
    """dets: [(obs, catalogue index)]. Measures the track in every VIS exposure of the observations it was
    detected in (short 89.5-s exposures only when the stack S/N exceeds 40, otherwise they are too shallow)."""
    cats, sky, snr_stack = {}, [], []
    for oid, i in dets:
        c = np.load(os.path.join(WORK, "cat", oid + ".npz"))
        cats[oid] = {k: c[k] for k in ("ra_c", "dec_c", "flux", "fluxerr", "fr", "flag")}
        sky.append((float(c["epoch_jd"][0]), float(c["ra_c"][i]), float(c["dec_c"][i])))
        snr_stack.append(float(c["flux"][i] / c["fluxerr"][i]))
    sky.sort()
    pred = predict_fn(sky, None)
    use_short = float(np.median(snr_stack)) > 40
    jobs = [(oid, f) for oid, _ in dets for f in inv[oid]["vis"] if f["exp"] > 300 or use_short]

    def job(a):
        oid, f = a
        ra_p, de_p = pred(frame_mid_jd(f))
        try:
            r = frame_point(oid, f, float(ra_p), float(de_p), cats[oid])
        except Exception as e:  # noqa: BLE001
            r = dict(status="error: " + str(e)[:160])
        r.update(obs=oid, file=f["file"][:40])
        return r
    with cf.ThreadPoolExecutor(4) as ex:
        pts = list(ex.map(job, jobs))
    return dict(name=name, stack_points=sky, stack_snr=snr_stack, points=pts)


def calibrate(results):
    """sigma(snr) = sqrt((A1/snr)^2 + B1^2) per coordinate (arcsec) of a single-exposure centroid, from the
    residuals of the reference sources about each exposure's affine map (these include the stack-position
    error of the references, so the model is slightly conservative)."""
    sn, r = [], []
    for R in results:
        for p in R["points"]:
            if p.get("status") == "ok":
                for v, (a, b) in zip(p["ref_snr"], p["ref_res"]):
                    sn += [v, v]
                    r += [abs(a), abs(b)]
    sn, r = np.array(sn), np.array(r)
    edges = np.array([8, 12, 16, 24, 35, 50, 80, 150, 400, 1e5])
    xs, ys, ns = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (sn >= lo) & (sn < hi)
        if m.sum() >= 40:
            xs.append(np.median(sn[m]))
            ys.append(1.4826 * np.median(r[m]))
            ns.append(int(m.sum()))
    xs, ys = np.array(xs), np.array(ys)
    G = np.column_stack([1 / xs ** 2, np.ones_like(xs)])
    c, *_ = np.linalg.lstsq(G / ys[:, None] ** 2, np.ones_like(ys), rcond=None)   # relative weights
    A1, B1 = float(np.sqrt(max(c[0], 1e-8))), float(np.sqrt(max(c[1], 1e-10)))
    return A1, B1, dict(snr=np.round(xs, 1).tolist(), sigma_mas=np.round(ys * 1000, 2).tolist(), n=ns)


def point_sigma(p, A1, B1):
    """Per-coordinate error (arcsec) of one exposure: centroid error plus the error of the affine transfer."""
    return float(np.sqrt((A1 / p["snr"]) ** 2 + B1 ** 2 + p["ref_rms"] ** 2 / max(p["nref"] - 3, 1)))


def refit(R, A1, B1, snr_min=4.0, clip=4.0):
    """Fit with the observer-acceleration model; points whose 2-D residual exceeds clip sigma are dropped
    one at a time (worst first)."""
    from scipy.stats import chi2 as C2
    pts = [p for p in R["points"] if p.get("status") == "ok" and p["snr"] >= snr_min and p["nbad"] == 0]
    pts.sort(key=lambda p: p["jd"])
    if len(pts) < 4:
        R["fit"] = dict(status=f"only {len(pts)} usable exposures")
        return R
    jd0, ra0, de0 = pts[0]["jd"], pts[0]["ra"], pts[0]["dec"]
    acc = M.accel_dir(ra0, de0, jd0)
    P = []
    for p in pts:
        x, y = local_xy(p["ra"], p["dec"], ra0, de0)
        P.append(((p["jd"] - jd0) * 24, float(x), float(y), point_sigma(p, A1, B1)))
    keep = list(range(len(P)))
    dropped = []
    while True:
        f = M.fit_track([P[j] for j in keep], acc)
        z = np.array(f["res"]) / np.array([P[j][3] for j in keep])
        w = int(np.argmax(z))
        if z[w] <= clip or len(keep) <= 4:
            break
        dropped.append(keep.pop(w))
    for j, p in enumerate(pts):
        p["used"] = j in keep
    pval = float(C2.sf(f["chi2"], f["dof"])) if f["dof"] > 0 else None
    R["fit"] = dict(status="ok", n=len(keep), n_dropped=len(dropped), jd0=jd0, ra0=ra0, dec0=de0,
                    chi2=round(f["chi2"], 2), dof=f["dof"], pval=pval,
                    rate=round(float(np.hypot(f["vx"], f["vy"])), 4), k=f["k"], ek=f["ek"], dist=f["dist"],
                    C=acc[2], elong=round(acc[3], 2), rms_mas=round(float(np.sqrt(np.mean(np.square(f["res"])) / 2)) * 1000, 1))
    return R


def horizons_check(R, K):
    """Residuals of the single-exposure positions from the JPL ephemeris (known objects): the mean offset
    is the ephemeris error; the scatter about a linear drift of the offset tests the error model."""
    tr = K.get("track")
    if not tr:
        return None
    from scipy.interpolate import CubicSpline
    jd = np.array(tr["jd"])
    fra, fde = CubicSpline(jd, tr["ra"]), CubicSpline(jd, tr["dec"])
    use = [p for p in R["points"] if p.get("used")]
    t = np.array([(p["jd"] - use[0]["jd"]) * 24 for p in use])
    d = np.array([local_xy(p["ra"], p["dec"], float(fra(p["jd"])), float(fde(p["jd"]))) for p in use])
    A = np.column_stack([np.ones_like(t), t])
    out = dict(mean_offset_arcsec=np.round(d.mean(0), 3).tolist(), unc3_arcsec=K.get("unc3_arcsec"))
    chi = 0.0
    sig = np.array([point_sigma(p, R["_A1"], R["_B1"]) for p in use])
    for k in (0, 1):
        c, *_ = np.linalg.lstsq(A / sig[:, None], d[:, k] / sig, rcond=None)
        chi += float((((d[:, k] - A @ c) / sig) ** 2).sum())
    out.update(chi2_about_drift=round(chi, 2), dof=2 * (len(use) - 2))
    return out


def main(argv):
    from scipy.stats import chi2 as C2
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    K = {o["name"]: o for o in load("known.json")["objects"]}
    known_of = {}
    if "--phase0-known" in argv:
        mot = load("motion.json")
        todo = [(t["ident"]["name"], [(d["obs"], d["i"]) for d in t["dets"]]) for t in mot["tier1"] if t.get("ident")]
        known_of = {n: n for n, _ in todo}
        tag = "phase0_known"
    elif "--phase1" in argv:
        # PHASE1_PLAN 7: securely identified known TNOs (validation) and kept candidates with VIS <= 25.5
        P = load("phase1_tracks.json")["tracks"]
        verdict = {r["name"]: r["verdict"] for r in load("phase1_vet.json")["tracks"]}
        todo = []
        for t in P:
            if t.get("ident"):
                known_of[t["name"]] = t["ident"]["name"]
            elif not (verdict.get(t["name"]) == "kept" and np.mean(t["mags"]) <= 25.5):
                continue
            todo.append((t["name"], [(d["obs"], d["i"]) for d in t["dets"]]))
        tag = "phase1"
    else:
        T = load(argv[argv.index("--tracks") + 1])
        T = T.get("tracks", T) if isinstance(T, dict) else T
        todo = [(t["name"], [(d["obs"], d["i"]) for d in t["dets"]]) for t in T]
        tag = argv[argv.index("--tag") + 1] if "--tag" in argv else "tracks"
    results = []
    for name, dets in todo:
        R = run_track(name, dets, inv)
        R["known"] = known_of.get(name)
        n_ok = sum(1 for p in R["points"] if p.get("status") == "ok")
        log(name, "exposures measured", n_ok, "of", len(R["points"]),
            sorted({p["status"] for p in R["points"] if p.get("status") != "ok"}))
        results.append(R)
    A1, B1, cal = calibrate(results)
    log("error model per coordinate: A1 = %.1f mas, B1 = %.2f mas" % (A1 * 1000, B1 * 1000), cal)
    for R in results:
        refit(R, A1, B1)
        R["_A1"], R["_B1"] = A1, B1
        kn = R.get("known")
        if kn in K and R["fit"].get("status") == "ok":
            R["horizons"] = horizons_check(R, K[kn])
            R["horizons_delta_au"] = K[kn]["delta_au"]
            F = R["fit"]
            if F.get("k") is not None:
                k_true = F["C"] / R["horizons_delta_au"]
                F["k_pull"] = round((F["k"] - k_true) / F["ek"], 3)      # PHASE1_PLAN 7: validation statistic
        log(R["name"], {k: R["fit"].get(k) for k in ("n", "n_dropped", "chi2", "dof", "pval", "rate", "dist", "rms_mas")},
            "k_pull", R["fit"].get("k_pull"), "Horizons:", R.get("horizons_delta_au"), R.get("horizons"))
        del R["_A1"], R["_B1"]
    fits_ok = [R["fit"] for R in results if R["fit"].get("status") == "ok" and R.get("known")]   # validation set
    chi, dof = sum(f["chi2"] for f in fits_ok), sum(f["dof"] for f in fits_ok)
    pulls = [R["fit"]["k_pull"] for R in results if R["fit"].get("k_pull") is not None]
    kchi = float(np.sum(np.square(pulls))) if pulls else None
    summary = dict(n_tracks=len(results), n_fit=len(fits_ok), chi2_total=round(chi, 2), dof_total=dof,
                   pval_total=float(C2.sf(chi, dof)) if dof else None,
                   k_pulls=pulls, k_pull_chi2=round(kchi, 3) if pulls else None,
                   k_pull_pval=float(C2.sf(kchi, len(pulls))) if pulls else None,
                   validation="PHASE1_PLAN 7: adopt for candidates only if k_pull_pval >= 0.01")
    log("summary", summary)
    save(f"single_{tag}.json", dict(error_model=dict(A1_mas=round(A1 * 1000, 2), B1_mas=round(B1 * 1000, 3), bins=cal),
                                    summary=summary, tracks=results))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
