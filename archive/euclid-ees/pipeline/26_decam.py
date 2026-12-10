"""PHASE2_PLAN A: DECam (NOIRLab 2022B-926258, UT 2023-12-31 P1-P5) along the Euclid parallax line, for every
phase-1 track that falls on a CCD.

usage: python3 26_decam.py headers    # all HDU headers of the needed exposures (archive header API, no pixels)
       python3 26_decam.py targets    # target list -> data/decam_targets.json   (before any pixel is read)
       python3 26_decam.py fetch      # only the CCDs the target grids touch
       python3 26_decam.py run        # stack, search, blanks per target -> work/dq2/res_*.json
       python3 26_decam.py summary    # A4 verdicts, A6 method gate, A5 two-night check -> data/decam_phase2.json
"""
import concurrent.futures as cf
import json
import os
import sys
import urllib.request
from functools import lru_cache

import numpy as np

from common import WORK, load, log, save
from ext_common import Observers, fit_track, predict

D = os.path.join(WORK, "dq2")
os.makedirs(D, exist_ok=True)
PIX = 0.263
FIELDS = {"P1": (6.851, 2.897), "P2": (8.15, 3.498), "P3": (9.852, 4.257), "P4": (11.352, 4.948), "P5": (12.853, 5.63)}
EDGE = 10 / PIX
MARGIN = 85.0            # arcsec around the window segment: blanks are shifted 20-70"
SEED_BLANK = 20261211
P1 = __import__("25_decam_pilot")    # shared helpers (snr_map, local_max, VisStatic, grid_wcs, ...)


# ----------------------------------------------------------------------------------------------- exposures
def exposures():
    rows = json.load(open(os.path.join(WORK, "dq", "find.json")))[1:]
    ex = {}
    for r in rows:
        if r["prod_type"] != "image" or r["exposure"] < 60 or r["ifilter"][0] not in "ri":
            continue
        obj = r["OBJECT"]
        field = obj[:2]
        night = "N1" if r["caldat"] == "2023-12-30" else "N0"
        if night == "N0" and not obj.endswith("stripe"):
            continue
        if night == "N1" and field != "P5" and not obj.endswith("stripe"):
            continue
        if night == "N1" and field == "P5" and obj != "P5_color":
            continue
        if night == "N0" and field not in ("P3", "P4", "P5"):
            continue
        ex[r["md5sum"]] = dict(md5=r["md5sum"], field=field, night=night, band=r["ifilter"][0], exp=r["exposure"],
                               key=os.path.basename(r["archive_filename"]).split("_o")[0], dateobs=r["dateobs_center"])
    return sorted(ex.values(), key=lambda e: e["dateobs"])


def jd_of(iso):
    from astropy.time import Time
    return Time(iso.replace("Z", ""), scale="utc").jd


def cmd_headers():
    def one(e):
        p = os.path.join(D, f"hdr_{e['key']}.json")
        if os.path.exists(p):
            return e["key"], "cached"
        raw = urllib.request.urlopen(f"https://astroarchive.noirlab.edu/api/header/{e['md5']}/?format=json",
                                     timeout=300).read()
        json.loads(raw)
        open(p, "wb").write(raw)
        return e["key"], len(raw)
    with cf.ThreadPoolExecutor(6) as ex:
        for k, n in ex.map(one, exposures()):
            log("header", k, n)


@lru_cache(maxsize=None)
def ccd_wcs(key):
    """[(hdu index, extname, WCS, nx, ny)] of one exposure from its archived headers."""
    from astropy.io import fits
    from astropy.wcs import WCS
    H = json.load(open(os.path.join(D, f"hdr_{key}.json")))
    out = []
    for k, h in enumerate(H):
        if k == 0 or "CCDNUM" not in h:
            continue
        hd = fits.Header()
        for kk, v in h.items():
            if kk in ("COMMENT", "HISTORY", "") or isinstance(v, (list, dict)):
                continue
            try:
                hd[kk] = v
            except Exception:       # noqa: BLE001
                pass
        hd["NAXIS"] = 2
        out.append((k, h["EXTNAME"], WCS(hd), int(h.get("ZNAXIS1") or h["NAXIS1"]), int(h.get("ZNAXIS2") or h["NAXIS2"])))
    return out


def on_ccd(key, ra, dec, edge=EDGE):
    for k, name, w, nx, ny in ccd_wcs(key):
        x, y = w.all_world2pix(ra, dec, 0)
        if edge <= x < nx - edge and edge <= y < ny - edge:
            return k, name
    return None


# ----------------------------------------------------------------------------------------------- targets
def window(dist):
    if dist and dist[3] is not None and dist[3] >= 3:
        d, lo, hi = dist[0], dist[1], dist[2]
        return [max(15.0, d - 3 * (d - lo)), min(150.0, d + 3 * (hi - d))]
    if dist and dist[1]:
        return [max(15.0, dist[1]), 150.0]
    return [15.0, 150.0]


def _line(args):
    name, epochs, t_ref = args
    O = Observers()
    t = dict(epochs=epochs)
    out = []
    for dl in np.geomspace(10, 200, 48):
        b, p, cov, chi2, dof = fit_track(O, t, dl)
        ra, de, cv = predict(b, p, cov, "w84", t_ref)
        out.append(dict(delta=float(dl), ra=float(ra[0]), dec=float(de[0]),
                        sig=float(np.sqrt(np.max(np.linalg.eigvalsh(cv[0])))), chi2=chi2))
    return name, out


def line_at(line, delta):
    lg = np.log([q["delta"] for q in line])
    return (float(np.interp(np.log(delta), lg, [q["ra"] for q in line])),
            float(np.interp(np.log(delta), lg, [q["dec"] for q in line])))


def cmd_targets():
    E = exposures()
    tref = {f: float(np.mean([jd_of(e["dateobs"]) for e in E if e["field"] == f and e["night"] == "N1"])) for f in FIELDS}
    first = {f: [e for e in E if e["field"] == f and e["night"] == "N1"][0]["key"] for f in FIELDS}
    T = {t["name"]: t for t in load("phase1_tracks.json")["tracks"]}
    pg = {t["name"]: t for t in load("page1.json")["tracks"]}
    jobs = []
    for n, t in pg.items():
        if t["st"] not in ("kept", "known"):
            continue
        for f, (ra0, de0) in FIELDS.items():
            if np.hypot((t["ra"] - ra0) * np.cos(np.radians(de0)), t["dec"] - de0) < 1.35:
                ep = [dict(jd=d["jd"], ra=d["ra"], dec=d["dec"], mag=d["mag"]) for d in T[n]["dets"]]
                jobs.append(((n, f), ep, tref[f]))
    log(len(jobs), "track-field pairs near a field")
    lines = {}
    with cf.ProcessPoolExecutor(4) as ex:
        for (n, f), L in ex.map(_line, [(k, ep, tr) for k, ep, tr in jobs], chunksize=4):
            lines[(n, f)] = L
    out = []
    for (n, f), L in lines.items():
        t = pg[n]
        w = window(t.get("dist"))
        dref = t["dist"][0] if t.get("dist") and t["dist"][3] and t["dist"][3] >= 3 else float(np.sqrt(w[0] * w[1]))
        ra, de = line_at(L, dref)
        c = on_ccd(first[f], ra, de)
        if c is None:
            continue
        out.append(dict(name=n, field=f, st=t["st"], ident=((T[n].get("ident") or {}).get("name")),
                        vis=t["vis"], dist=t.get("dist"), dist_true=t.get("dist_true"), window=w, ref_delta=dref,
                        ccd=c[1], t_ref=tref[f], line=L,
                        pilot=n in ("P1-570", "P1-592", "P1-574", "P1-540")))
    # a track in the overlap of two fields keeps the field where it is farther from the edge (first match kept)
    seen, final = set(), []
    for o in sorted(out, key=lambda o: o["name"]):
        if o["name"] in seen:
            continue
        seen.add(o["name"])
        final.append(o)
    save("decam_targets.json", dict(
        note="PHASE2_PLAN A2: phase-1 known + kept tracks whose line point at the reference distance falls on a CCD "
             "(>=10\" from the edge) of the first UT 2023-12-31 exposure of a DECam field. Written before any pixel.",
        t_ref=tref, n=len(final), n_known=sum(o["st"] == "known" for o in final),
        targets=[{k: v for k, v in o.items() if k != "line"} for o in final]))
    json.dump({o["name"]: o for o in final}, open(os.path.join(D, "targets_full.json"), "w"))
    for f in FIELDS:
        sel = [o for o in final if o["field"] == f]
        log(f, len(sel), "targets,", sum(o["st"] == "known" for o in sel), "known; VIS<24.5:",
            sum(o["vis"] < 24.5 for o in sel), " <25:", sum(o["vis"] < 25 for o in sel))


# ----------------------------------------------------------------------------------------------- geometry per target
def targets_full():
    return json.load(open(os.path.join(D, "targets_full.json")))


def seg_points(o, n=40):
    w = o["window"]
    return [line_at(o["line"], d) for d in np.geomspace(w[0], w[1], n)]


def grid_of(o):
    """Tangent grid centred on the middle of the window segment, covering it plus MARGIN."""
    pts = np.array(seg_points(o))
    ra0, de0 = line_at(o["line"], float(np.sqrt(o["window"][0] * o["window"][1])))
    dx = (pts[:, 0] - ra0) * np.cos(np.radians(de0)) * 3600
    dy = (pts[:, 1] - de0) * 3600
    half = float(np.max(np.hypot(dx, dy))) + MARGIN
    npx = int(2 * half / PIX) | 1
    return ra0, de0, npx


def needed_ccds(o, key):
    from astropy.wcs import WCS  # noqa: F401
    ra0, de0, npx = grid_of(o)
    gw = P1.grid_wcs(ra0, de0, npx)
    g = np.linspace(0, npx - 1, 9)
    xx, yy = np.meshgrid(g, g)
    r, d = gw.all_pix2world(xx.ravel(), yy.ravel(), 0)
    pts = list(zip(r, d)) + seg_points(o, 20)
    hits = set()
    for k, name, w, nx, ny in ccd_wcs(key):
        x, y = w.all_world2pix([p[0] for p in pts], [p[1] for p in pts], 0)
        if np.any((x >= 0) & (x < nx) & (y >= 0) & (y < ny)):
            hits.add(k)
    return sorted(hits)


def cmd_fetch(night="N1"):
    T = targets_full()
    E = [e for e in exposures() if e["night"] == night]
    plan = {}
    for e in E:
        hd = set()
        for o in T.values():
            if o["field"] == e["field"]:
                hd |= set(needed_ccds(o, e["key"]))
        plan[e["key"]] = (e, sorted(hd))
    log("CCDs to fetch:", sum(len(v[1]) for v in plan.values()), "over", len(plan), "exposures")

    def one(item):
        key, (e, hd) = item
        p = os.path.join(D, key + ".fits")
        if os.path.exists(p):
            return key, "cached"
        url = f"https://astroarchive.noirlab.edu/api/retrieve/{e['md5']}/?hdus=" + ",".join(str(h) for h in [0] + hd)
        for k in range(5):
            try:
                raw = urllib.request.urlopen(url, timeout=900).read()
                open(p + ".tmp", "wb").write(raw)
                os.replace(p + ".tmp", p)
                return key, len(raw)
            except Exception as ex:      # noqa: BLE001
                log("retry", k, key, ex)
        return key, None
    with cf.ThreadPoolExecutor(4) as ex:
        for k, n in ex.map(one, plan.items()):
            log("fetched", k, n)


# ----------------------------------------------------------------------------------------------- calibration
def gaia_region(ra, dec, r_deg):
    p = os.path.join(D, f"gaia_{ra:.3f}_{dec:.3f}.json")
    if os.path.exists(p):
        return json.load(open(p))
    from common import tap
    q = (f"SELECT ra, dec, pmra, pmdec FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r_deg})) AND phot_g_mean_mag < 20.5")
    rows = tap(q, url="https://gea.esac.esa.int/tap-server/tap/sync")
    f = lambda v: float(v) if v not in ("", None) else 0.0
    out = [[f(r["ra"]) + f(r["pmra"]) / 3.6e6 / np.cos(np.radians(f(r["dec"]))) * 7.99,
            f(r["dec"]) + f(r["pmdec"]) / 3.6e6 * 7.99] for r in rows]
    json.dump(out, open(p, "w"))
    return out


@lru_cache(maxsize=14)
def calib(key, extname):
    """Background-subtracted CCD (float32), global rms, WCS with a Gaia shift applied, ZP, FWHM (arcsec)."""
    import sep
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.spatial import cKDTree
    hl = fits.open(os.path.join(D, key + ".fits"))
    h = hl[extname]
    data = np.ascontiguousarray(h.data.astype(np.float32))
    bkg = sep.Background(data)
    sub = data - bkg.back()
    w = WCS(h.header)
    ny, nx = sub.shape
    rc, dc = w.all_pix2world(nx / 2, ny / 2, 0)
    G = np.array(gaia_region(round(float(rc), 3), round(float(dc), 3), 0.16))
    obj = sep.extract(sub, 10, err=bkg.globalrms, minarea=8)
    ora, ode = w.all_pix2world(obj["x"], obj["y"], 0)
    dx = dy = 0.0
    nm = 0
    if len(G) > 3 and len(obj) > 3:
        cd = np.cos(np.radians(float(dc)))
        tr = cKDTree(np.c_[G[:, 0] * cd, G[:, 1]])
        dd, ii = tr.query(np.c_[ora * cd, ode], distance_upper_bound=1.5 / 3600)
        m = np.isfinite(dd)
        nm = int(m.sum())
        if nm >= 3:
            dx = float(np.median(G[ii[m], 0] - ora[m]))
            dy = float(np.median(G[ii[m], 1] - ode[m]))
    zp = float(hl[0].header.get("MAGZERO") or h.header.get("MAGZERO"))
    fw = float(h.header.get("FWHM", 4.5)) * PIX
    return sub, float(bkg.globalrms), w, dx, dy, zp, fw, nm, float(hl[0].header.get("MJD-OBS", 0))


def frames_for(o, gw, npx, night="N1", need_fn=None):
    from scipy.ndimage import map_coordinates
    from astropy.io import fits
    yy, xx = np.mgrid[:npx, :npx]
    ra, dec = gw.all_pix2world(xx, yy, 0)
    out = []
    for e in exposures():
        if e["field"] != o["field"] or e["night"] != night:
            continue
        p = os.path.join(D, e["key"] + ".fits")
        if not os.path.exists(p):
            continue
        have = {h.name for h in fits.open(p)[1:]}
        need = set(need_fn(e["key"]) if need_fn else needed_ccds(o, e["key"]))
        names = [nm for k, nm, *_ in ccd_wcs(e["key"]) if k in need and nm in have]
        img = np.full((npx, npx), np.nan, np.float32)
        info = None
        for nm in names:
            sub, rms, w, dx, dy, zp, fw, ng, mjd = calib(e["key"], nm)
            x, y = w.all_world2pix((ra - dx).ravel(), (dec - dy).ravel(), 0)
            ny_, nx_ = sub.shape
            ok = (x > 0) & (x < nx_ - 1) & (y > 0) & (y < ny_ - 1)
            if not ok.any():
                continue
            scale = 10 ** (-0.4 * (zp - 30.0)) * (10 ** (-0.4 * 0.25) if e["band"] == "i" else 1.0)
            v = np.full(x.shape, np.nan, np.float32)
            v[ok] = map_coordinates(sub, [y[ok], x[ok]], order=1) * scale
            v = v.reshape(npx, npx)
            fill = np.isnan(img) & np.isfinite(v)
            img[fill] = v[fill]
            info = dict(key=e["key"], band=e["band"], rms=rms * scale, fwhm=fw, n_gaia=ng,
                        shift_mas=[round(dx * 3.6e6 * np.cos(np.radians(dec[0, 0])), 1), round(dy * 3.6e6, 1)])
        if info:
            out.append((img, info))
    return out


def combine(frames):
    cube = np.array([f[0] for f in frames])
    rms = np.array([f[1]["rms"] for f in frames], np.float32)[:, None, None]
    w8 = 1 / rms ** 2
    if len(frames) >= 4:
        med = np.nanmedian(cube, 0)
        cube = np.where(np.abs(cube - med) > 4 * rms, np.nan, cube)
    elif len(frames) == 2:
        a, b = cube
        bad = np.abs(a - b) > 5 * np.sqrt(rms[0] ** 2 + rms[1] ** 2)
        lo = np.fmin(a, b)
        cube = np.array([np.where(bad, lo, a), np.where(bad, lo, b)])
    wc = np.where(np.isfinite(cube), w8, 0.0)
    den = wc.sum(0)
    return (np.nansum(cube * wc, 0) / np.where(den > 0, den, np.nan)).astype(np.float32)


# ----------------------------------------------------------------------------------------------- search
@lru_cache(maxsize=64)
def vis_tree(obs_tuple):
    return obs_tuple


def fine_line(o, gw, d0=10.0, d1=200.0, n=4000):
    dl = np.geomspace(d0, d1, n)
    lg = np.log([q["delta"] for q in o["line"]])
    ra = np.interp(np.log(dl), lg, [q["ra"] for q in o["line"]])
    de = np.interp(np.log(dl), lg, [q["dec"] for q in o["line"]])
    sg = np.interp(np.log(dl), lg, [q["sig"] for q in o["line"]])
    x, y = gw.all_world2pix(ra, de, 0)
    # thin to ~1 px spacing
    keep = [0]
    for i in range(1, n):
        if np.hypot(x[i] - x[keep[-1]], y[i] - y[keep[-1]]) >= 1.0:
            keep.append(i)
    k = np.array(keep)
    return dl[k], x[k], y[k], sg[k]


def search_one(o):
    TR = {t["name"]: t for t in load("phase1_tracks.json")["tracks"]}
    ra0, de0, npx = grid_of(o)
    gw = P1.grid_wcs(ra0, de0, npx)
    fr = frames_for(o, gw, npx)
    if not fr:
        return dict(name=o["name"], status="no data")
    st = combine(fr)
    fwhm = float(np.median([f[1]["fwhm"] for f in fr]))
    np.save(os.path.join(D, f"stack_{o['name']}.npy"), st)
    snr, flux = P1.snr_map(st, fwhm)
    good = np.isfinite(st)
    from scipy.ndimage import convolve
    sgm = fwhm / 2.3548 / PIX
    r_ = int(np.ceil(3 * sgm))
    yy, xx = np.mgrid[-r_:r_ + 1, -r_:r_ + 1]
    k = np.exp(-(xx ** 2 + yy ** 2) / (2 * sgm * sgm)); k /= k.sum()
    fsd = 1.4826 * np.nanmedian(np.abs(flux[good] - np.nanmedian(flux[good])))
    lim3 = float(30 - 2.5 * np.log10(3 * fsd))
    lsn = {}
    for b in ("r", "i"):
        try:
            lsn[b] = P1.snr_map(ls_cutout_sized(ra0, de0, npx, b), 1.3)[0]
        except Exception as ex:     # noqa: BLE001
            log("LS failed", o["name"], b, ex)
    vis = P1.VisStatic(TR[o["name"]]["dets"])
    rmag = lambda x, y: (30 - 2.5 * np.log10(flux[int(round(y)), int(round(x))])
                         if 0 <= int(round(y)) < npx and 0 <= int(round(x)) < npx and flux[int(round(y)), int(round(x))] > 0 else 99.0)
    dl, lx, ly, sg = fine_line(o, gw)
    w0, w1 = o["window"]
    inw = (dl >= w0) & (dl <= w1)

    def valid_peak(xs, ys, exclude=None):
        best = None
        for x, y in zip(xs, ys):
            v, px, py = P1.local_max(snr, x, y, r=2)
            if not np.isfinite(v):
                continue
            if exclude is not None and np.hypot(px - exclude[0], py - exclude[1]) < 5 / PIX:
                continue
            if best is not None and v <= best[0]:
                continue
            if abs(rmag(px, py) - o["vis"]) >= 0.75:
                continue
            if P1.is_static(lsn, px, py, vis=vis, gw=gw):
                continue
            best = (v, px, py)
        return best
    # profile for plots (every 4th point, whole line)
    prof = []
    for i in range(0, len(dl), 4):
        v, px, py = P1.local_max(snr, lx[i], ly[i], r=2)
        prof.append([round(float(dl[i]), 3), None if not np.isfinite(v) else round(float(v), 2)])
    res = dict(name=o["name"], field=o["field"], st=o["st"], ident=o["ident"], vis=o["vis"], window=o["window"],
               dist=o["dist"], dist_true=o["dist_true"], pilot=o["pilot"], n_frames=len(fr), fwhm=fwhm, lim3=lim3,
               frames=[f[1] for f in fr], centre=[ra0, de0], npx=npx, profile=prof, peak=None,
               line_coverage=float(np.mean([np.isfinite(st[int(round(y)), int(round(x))]) if 0 <= int(round(y)) < npx
                                            and 0 <= int(round(x)) < npx else False for x, y in zip(lx[inw], ly[inw])])))
    pk = valid_peak(lx[inw], ly[inw])
    if pk:
        v, px, py = pk
        xi_, yi_ = int(px), int(py)
        box = snr[yi_ - 2:yi_ + 3, xi_ - 2:xi_ + 3]
        wb = np.clip(np.nan_to_num(box), 0, None)
        yy_, xx_ = np.mgrid[-2:3, -2:3]
        cx, cy = xi_ + (wb * xx_).sum() / wb.sum(), yi_ + (wb * yy_).sum() / wb.sum()
        # continuous distance on a fine line
        dlf = np.geomspace(10, 200, 40000)
        lg = np.log([q["delta"] for q in o["line"]])
        fra = np.interp(np.log(dlf), lg, [q["ra"] for q in o["line"]])
        fde = np.interp(np.log(dlf), lg, [q["dec"] for q in o["line"]])
        fx, fy = gw.all_world2pix(fra, fde, 0)
        j = int(np.argmin(np.hypot(fx - cx, fy - cy)))
        jj = min(j + 100, len(dlf) - 1)
        slope = np.hypot(fx[jj] - fx[j], fy[jj] - fy[j]) * PIX / (dlf[jj] - dlf[j])
        sig_line = float(np.interp(np.log(dlf[j]), lg, [q["sig"] for q in o["line"]]))
        e_pos = float(np.sqrt((fwhm / 2.3548 / v) ** 2 + 0.03 ** 2 + sig_line ** 2))
        pra, pde = gw.all_pix2world(cx, cy, 0)
        res["peak"] = dict(snr=float(v), x=float(cx), y=float(cy), ra=float(pra), dec=float(pde), delta=float(dlf[j]),
                           delta_err=float(e_pos / slope), off_line_arcsec=float(np.hypot(fx[j] - cx, fy[j] - cy) * PIX),
                           pos_err_arcsec=e_pos, r_mag=float(rmag(px, py)))
    # blanks
    rng = np.random.default_rng([SEED_BLANK, int(o["name"][3:])])
    ex_ = (res["peak"]["x"], res["peak"]["y"]) if res["peak"] else None
    blanks = []
    for _ in range(200):
        rr, aa = rng.uniform(20, 70) / PIX, rng.uniform(0, 2 * np.pi)
        b = valid_peak(lx[inw] + rr * np.cos(aa), ly[inw] + rr * np.sin(aa), exclude=ex_)
        blanks.append(None if b is None else round(float(b[0]), 2))
    res["blanks"] = blanks
    bv = np.array([b if b is not None else -np.inf for b in blanks])
    res["blank_ge5"] = float(np.mean(bv >= 5))
    if res["peak"]:
        res["fap"] = float(np.mean(bv >= res["peak"]["snr"]))
    if o["st"] == "known":
        res["horizons"] = horizons_at(o)
        if res["peak"] and res["horizons"]:
            h = res["horizons"]
            res["peak"]["off_horizons_arcsec"] = float(np.hypot((res["peak"]["ra"] - h["ra"]) * np.cos(np.radians(h["dec"])),
                                                                res["peak"]["dec"] - h["dec"]) * 3600)
    json.dump(res, open(os.path.join(D, f"res_{o['name']}.json"), "w"))
    return dict(name=o["name"], st=o["st"], vis=o["vis"], snr=res["peak"] and res["peak"]["snr"], fap=res.get("fap"))


def horizons_at(o):
    try:
        w, e = P1.horizons_w84(o["ident"], o["t_ref"])
        return dict(ra=float(w["R.A.___(ICRF)"]), dec=float(w["DEC____(ICRF)"]), delta=float(e["delta"]),
                    smaa3=float(w["SMAA_3sig"]) if w.get("SMAA_3sig") not in (None, "n.a.") else None)
    except Exception as ex:      # noqa: BLE001
        log("horizons failed", o["ident"], ex)
        return None


def ls_cutout_sized(ra0, de0, npx, band):
    """Legacy Survey cutout (<= 3000 px) resampled onto the grid; cached by centre."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    p = os.path.join(D, f"ls_{ra0:.5f}_{de0:.5f}_{band}.fits")
    if not os.path.exists(p):
        size = min(3000, int(npx * PIX / 0.262) + 40)
        url = (f"https://www.legacysurvey.org/viewer/fits-cutout?ra={ra0:.6f}&dec={de0:.6f}&layer=ls-dr10"
               f"&pixscale=0.262&bands={band}&size={size}")
        from common import get
        raw = get(url, timeout=600)
        open(p + ".tmp", "wb").write(raw)
        os.replace(p + ".tmp", p)
    h = fits.open(p)[0]
    w = WCS(h.header).celestial
    gw = P1.grid_wcs(ra0, de0, npx)
    yy, xx = np.mgrid[:npx, :npx]
    r, d = gw.all_pix2world(xx, yy, 0)
    x, y = w.all_world2pix(r, d, 0)
    return map_coordinates(np.squeeze(h.data).astype(np.float32), [y, x], order=1, cval=np.nan)


def _run_one(o):
    p = os.path.join(D, f"res_{o['name']}.json")
    if os.path.exists(p):
        r = json.load(open(p))
        return dict(name=o["name"], st=o["st"], vis=o["vis"], snr=r["peak"] and r["peak"]["snr"], fap=r.get("fap"))
    try:
        return search_one(o)
    except Exception as ex:     # noqa: BLE001
        import traceback
        log("FAILED", o["name"], ex, traceback.format_exc()[-800:])
        return dict(name=o["name"], status="failed")


def cmd_run(only=None):
    T = targets_full()
    todo = sorted(T.values(), key=lambda o: (o["field"], o["ccd"], o["name"]))
    if only:
        todo = [o for o in todo if o["name"] in only]
    # LS cutouts first, in threads (network bound)
    def ls(o):
        ra0, de0, npx = grid_of(o)
        for b in ("r", "i"):
            try:
                ls_cutout_sized(ra0, de0, npx, b)
            except Exception as ex:     # noqa: BLE001
                log("LS prefetch failed", o["name"], b, ex)
        return o["name"]
    with cf.ThreadPoolExecutor(8) as ex:
        for i, n in enumerate(ex.map(ls, todo)):
            if i % 50 == 0:
                log("LS", i, len(todo))
    with cf.ProcessPoolExecutor(4) as ex:
        for i, r in enumerate(ex.map(_run_one, todo, chunksize=6)):
            log(i, r)


# ----------------------------------------------------------------------------------------------- A5 two nights
def twonight_one(args):
    o, delta = args
    E0 = [e for e in exposures() if e["field"] == o["field"] and e["night"] == "N0"
          and os.path.exists(os.path.join(D, e["key"] + ".fits"))]
    if not E0:
        return o["name"], dict(status="no N0 data")
    t0 = float(np.mean([jd_of(e["dateobs"]) for e in E0]))
    TR = {t["name"]: t for t in load("phase1_tracks.json")["tracks"]}
    ep = [dict(jd=d["jd"], ra=d["ra"], dec=d["dec"], mag=d["mag"]) for d in TR[o["name"]]["dets"]]
    O = Observers()
    b, pp, cov, chi2, dof = fit_track(O, dict(epochs=ep), delta)
    ra, de, cv = predict(b, pp, cov, "w84", t0)
    ra, de = float(ra[0]), float(de[0])
    sig = float(np.sqrt(np.max(np.linalg.eigvalsh(cv[0]))))
    npx = int(2 * 60 / PIX) | 1
    gw = P1.grid_wcs(ra, de, npx)
    g = np.linspace(0, npx - 1, 5)
    xx, yy = np.meshgrid(g, g)
    cr, cd_ = gw.all_pix2world(xx.ravel(), yy.ravel(), 0)

    def need(key):
        out = []
        for k, nm, w, nx, ny in ccd_wcs(key):
            x, y = w.all_world2pix(cr, cd_, 0)
            if np.any((x >= 0) & (x < nx) & (y >= 0) & (y < ny)):
                out.append(k)
        return out
    fr = frames_for(o, gw, npx, night="N0", need_fn=need)
    if not fr:
        return o["name"], dict(status="not on N0 CCDs")
    st = combine(fr)
    fwhm = float(np.median([f[1]["fwhm"] for f in fr]))
    snr, flux = P1.snr_map(st, fwhm)
    c = (npx - 1) / 2
    r_ = max(3, int(np.ceil(3 * np.hypot(sig, 0.1) / PIX)))
    v, px, py = P1.local_max(snr, c, c, r=r_)
    try:
        lsn = {bb: P1.snr_map(ls_cutout_sized(ra, de, npx, bb), 1.3)[0] for bb in ("r", "i")}
        static = bool(np.isfinite(v) and P1.is_static(lsn, px, py))
    except Exception:       # noqa: BLE001
        static = None
    rng = np.random.default_rng([SEED_BLANK + 1, int(o["name"][3:])])
    bl = []
    for _ in range(200):
        rr, aa = rng.uniform(12, 50) / PIX, rng.uniform(0, 2 * np.pi)
        bv, _, _ = P1.local_max(snr, c + rr * np.cos(aa), c + rr * np.sin(aa), r=r_)
        bl.append(float(bv) if np.isfinite(bv) else -np.inf)
    bl = np.array(bl)
    np.save(os.path.join(D, f"stackN0_{o['name']}.npy"), st)
    return o["name"], dict(status="ok", t0=t0, pred=[ra, de], pred_sig=sig, n_frames=len(fr),
                           exptime=[f[1]["key"] for f in fr], snr=float(v) if np.isfinite(v) else None,
                           off_pred_arcsec=float(np.hypot(px - c, py - c) * PIX), static=static,
                           fap=float(np.mean(bl >= v)) if np.isfinite(v) else None,
                           lim3=float(30 - 2.5 * np.log10(3 * 1.4826 * np.nanmedian(np.abs(flux - np.nanmedian(flux))))))


def cmd_twonight():
    T = targets_full()
    S = load("decam_phase2.json")
    todo = [(T[r["name"]], r["delta"]) for r in S["rows"]
            if r["field"] in ("P3", "P4", "P5") and r["verdict"] in ("再发现", "存疑")]
    log(len(todo), "targets for the two-night check")
    out = {}
    with cf.ProcessPoolExecutor(4) as ex:
        for n, r in ex.map(twonight_one, todo):
            out[n] = r
            log(n, r.get("status"), r.get("snr"), r.get("off_pred_arcsec"), r.get("fap"), r.get("static"))
    S["twonight"] = out
    save("decam_phase2.json", S)


# ----------------------------------------------------------------------------------------------- verdicts (A4, A6)
def verdict(r):
    lim5 = r["lim3"] - 2.5 * np.log10(5 / 3)
    pk = r.get("peak")
    if pk:
        on_line = pk["off_line_arcsec"] <= 3 * pk["pos_err_arcsec"] + 0.1
        fap = r.get("fap", 1.0)
        if pk["snr"] >= 5 and on_line and fap < 0.01:
            return "再发现", lim5
        if pk["snr"] >= 4 and on_line and fap < 0.05:
            return "存疑", lim5
    if r.get("line_coverage", 0) < 0.5:
        return "无覆盖", lim5
    return ("应可见但未见" if r["vis"] <= r["lim3"] - 0.3 else "太暗"), lim5


def cmd_summary():
    T = targets_full()
    rows = []
    for o in T.values():
        p = os.path.join(D, f"res_{o['name']}.json")
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        v, lim5 = verdict(r)
        pk = r.get("peak") or {}
        row = dict(name=r["name"], field=r["field"], st=r["st"], ident=r["ident"], vis=r["vis"], pilot=r["pilot"],
                   window=r["window"], dist_euclid=r["dist"], n_frames=r["n_frames"], lim3=round(r["lim3"], 2),
                   lim5=round(lim5, 2), coverage=round(r["line_coverage"], 2), verdict=v,
                   blank_ge5=r["blank_ge5"], fap=r.get("fap"))
        if pk:
            row.update(snr=round(pk["snr"], 2), delta=round(pk["delta"], 3), delta_err=round(pk["delta_err"], 3),
                       off_line=round(pk["off_line_arcsec"], 3), pos_err=round(pk["pos_err_arcsec"], 3),
                       r_mag=round(pk["r_mag"], 2), ra=pk["ra"], dec=pk["dec"])
        if r.get("horizons"):
            h = r["horizons"]
            row["delta_horizons"] = h["delta"]
            if pk:
                row["off_horizons"] = round(pk.get("off_horizons_arcsec", np.nan), 3)
                e = np.hypot(pk["delta_err"], 0.005 * h["delta"])
                row["dist_ok"] = bool(abs(pk["delta"] - h["delta"]) <= 3 * e)
        rows.append(row)
    known = [r for r in rows if r["st"] == "known" and r["vis"] <= r["lim5"]]
    ok = [r for r in known if r["verdict"] == "再发现" and r.get("dist_ok")]
    gate = dict(n_known_reachable=len(known), n_ok=len(ok),
                frac=round(len(ok) / len(known), 3) if known else None,
                passed=bool(known) and len(ok) / len(known) >= 0.8,
                detail=[(r["name"], r["ident"], r["vis"], r["lim5"], r["verdict"], r.get("delta"), r.get("delta_horizons"))
                        for r in known])
    from collections import Counter
    cnt = {st: dict(Counter(r["verdict"] for r in rows if r["st"] == st)) for st in ("known", "kept")}
    out = dict(gate=gate, counts=cnt, rows=sorted(rows, key=lambda r: (r["field"], r["name"])))
    save("decam_phase2.json", out)
    log("gate", {k: v for k, v in gate.items() if k != "detail"})
    for d in gate["detail"]:
        log("  known", d)
    log("counts", cnt)
    for r in rows:
        if r["st"] == "kept" and r["verdict"] in ("再发现", "存疑"):
            log("  cand", r["name"], r["vis"], r["verdict"], r.get("snr"), r.get("delta"), r.get("fap"), r.get("off_line"))


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "twonight":
        cmd_twonight()
        sys.exit()
    if a == "summary":
        cmd_summary()
        sys.exit()
    if a == "run":
        cmd_run(sys.argv[2:] or None)
        sys.exit()
    if a == "fetch":
        cmd_fetch(sys.argv[2] if len(sys.argv) > 2 else "N1")
    else:
        dict(headers=cmd_headers, targets=cmd_targets)[a]()
