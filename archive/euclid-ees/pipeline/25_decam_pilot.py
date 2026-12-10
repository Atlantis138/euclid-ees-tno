"""Quick DECam look (exploratory, not pre-registered): can two known TNOs and two of the best phase-1
candidates in the DECam P5_color field (2023-12-31 UT, r 4x120 s + i 4x120 s) be found again?

For each target: fit the straight-line motion model of ext_common to the phase-1 Euclid stack positions at
trial distances 10-200 AU, predict the DECam (W84) position at the mid-time of the r+i sequence -> the
"parallax line". Stack the r+i frames (no shift: the bodies move ~0.1" in 24 min), matched-filter S/N map,
and look along the line, marking the distance interval from the phase-1 single-exposure fit.

usage: python3 25_decam_pilot.py predict | fetch | stack | plot
"""
import json
import os
import sys
import urllib.request

import numpy as np

from common import WORK, load, log
from ext_common import Observers, fit_track, predict

D = os.path.join(WORK, "dq")
TARGETS = ["P1-570", "P1-592", "P1-574", "P1-540"]     # 2013 SE106, 2015 RN280, two candidates
T_REF = None


def exps(night="P5_color"):
    return [e for e in json.load(open(os.path.join(D, "exps.json"))) if e["obj"] == night]


def jd_of(iso):
    from astropy.time import Time
    return Time(iso.replace("Z", ""), scale="utc").jd


def t_ref():
    return float(np.mean([jd_of(e["dateobs"]) for e in exps()]))


def tracks():
    P = {t["name"]: t for t in load("phase1_tracks.json")["tracks"]}
    pg = {t["name"]: t for t in load("page1.json")["tracks"]}
    out = {}
    for n in TARGETS:
        t = P[n]
        out[n] = dict(name=n, ident=(t.get("ident") or {}).get("name"), vis=pg[n]["vis"], dist=pg[n].get("dist"),
                      dist_true=pg[n].get("dist_true"),
                      epochs=[dict(jd=d["jd"], ra=d["ra"], dec=d["dec"], mag=d["mag"]) for d in t["dets"]])
    return out


def horizons_w84(name, jd):
    """Horizons astrometric RA/Dec from the DECam site (W84) and delta from Euclid (as ext_bc_search)."""
    import urllib.parse
    from common import HORIZONS, get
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


def cmd_predict():
    O = Observers()
    tr = t_ref()
    res = {}
    for n, t in tracks().items():
        line = []
        for dl in np.geomspace(10, 200, 160):
            b, p, cov, chi2, dof = fit_track(O, t, dl)
            ra, de, cv = predict(b, p, cov, "w84", tr)
            line.append(dict(delta=float(dl), ra=float(ra[0]), dec=float(de[0]), chi2=chi2, dof=dof,
                             sig=float(np.sqrt(np.max(np.linalg.eigvalsh(cv[0]))))))
        hz = None
        if t["ident"]:
            w, e = horizons_w84(t["ident"], tr)
            hz = dict(ra=float(w["R.A.___(ICRF)"]), dec=float(w["DEC____(ICRF)"]), delta=float(e["delta"]), smaa3=float(w["SMAA_3sig"]))
        res[n] = dict(t, line=line, horizons=hz)
        log(n, t["ident"], "line", line[0]["ra"], line[-1]["ra"], "hz", hz)
    json.dump(dict(t_ref=tr, targets=res), open(os.path.join(D, "predict.json"), "w"), indent=1)


HALF = 130.0          # arcsec, half-size of the local grid around each line
PIX = 0.263           # arcsec / px (DECam)
RETRIEVE = "https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus={hdus}"


def line_centre(t):
    """Centre of the plotted window: the line point at the phase-1 distance (or 40 AU)."""
    dl = t["dist"][0] if t.get("dist") else 40.0
    L = t["line"]
    k = int(np.argmin([abs(q["delta"] - dl) for q in L]))
    return L[k]["ra"], L[k]["dec"]


def cmd_ccds():
    """Which CCD (extension) of the full exposure holds each target window."""
    from astropy.io import fits
    from astropy.wcs import WCS
    P = json.load(open(os.path.join(D, "predict.json")))
    hl = fits.open(os.path.join(D, "full_r.fits.fz"))
    need = {}
    for n, t in P["targets"].items():
        ra0, de0 = line_centre(t)
        hits = []
        for k, h in enumerate(hl):
            if k == 0 or h.header.get("CCDNUM") is None:
                continue
            w = WCS(h.header)
            ny, nx = h.header["NAXIS2"], h.header["NAXIS1"]
            pts = [(q["ra"], q["dec"]) for q in t["line"] if 15 <= q["delta"] <= 120] + [(ra0, de0)]
            x, y = w.all_world2pix([p[0] for p in pts], [p[1] for p in pts], 0)
            inside = np.sum((x > -400) & (x < nx + 400) & (y > -400) & (y < ny + 400))
            if inside:
                hits.append((k, h.header["EXTNAME"], int(inside)))
        need[n] = hits
        log(n, hits)
    json.dump(need, open(os.path.join(D, "ccds.json"), "w"))


def cmd_fetch():
    import concurrent.futures as cf
    need = json.load(open(os.path.join(D, "ccds.json")))
    hdus = sorted({h[0] for v in need.values() for h in v})
    jobs = []
    for e in json.load(open(os.path.join(D, "exps.json"))):
        p = os.path.join(D, e["key"] + ".fits")
        if not os.path.exists(p):
            jobs.append((e["image"], p))

    def one(a):
        md5, p = a
        url = RETRIEVE.format(md5=md5, hdus=",".join(str(h) for h in [0] + hdus))
        for k in range(4):
            try:
                raw = urllib.request.urlopen(url, timeout=600).read()
                open(p + ".tmp", "wb").write(raw)
                os.replace(p + ".tmp", p)
                return p, len(raw)
            except Exception as ex:      # noqa: BLE001
                log("retry", k, p, ex)
        return p, None
    with cf.ThreadPoolExecutor(6) as ex:
        for p, n in ex.map(one, jobs):
            log("fetched", os.path.basename(p), n)


def gaia_stars(ra, dec, r_deg):
    from common import tap
    q = (f"SELECT ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r_deg})) AND phot_g_mean_mag < 20.5")
    rows = tap(q)
    return rows


def grid_wcs(ra0, de0, npx):
    from astropy.wcs import WCS
    g = WCS(naxis=2)
    g.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    g.wcs.crval = [ra0, de0]
    g.wcs.crpix = [npx // 2 + 1, npx // 2 + 1]
    g.wcs.cdelt = [-PIX / 3600, PIX / 3600]      # east to the left, as on the sky
    return g


def cmd_stack():
    """Per target and night: resample every frame onto a tangent grid around the line, scale to a common
    zero point, refine the WCS by a shift against Gaia DR3 (proper motion to 2023.99), stack."""
    import sep
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    P = json.load(open(os.path.join(D, "predict.json")))
    E = json.load(open(os.path.join(D, "exps.json")))
    out = {}
    for n, t in P["targets"].items():
        ra0, de0 = line_centre(t)
        npx = int(2 * HALF / PIX) + 1
        gw = grid_wcs(ra0, de0, npx)
        yy, xx = np.mgrid[:npx, :npx]
        ra, dec = gw.all_pix2world(xx, yy, 0)
        G = gaia_stars(ra0, de0, 0.06)
        gra = np.array([g["ra"] + (g["pmra"] or 0) / 3.6e6 / np.cos(np.radians(g["dec"])) * 7.99 for g in G])
        gde = np.array([g["dec"] + (g["pmdec"] or 0) / 3.6e6 * 7.99 for g in G])
        nights = {}
        for e in E:
            p = os.path.join(D, e["key"] + ".fits")
            if not os.path.exists(p):
                continue
            hl = fits.open(p)
            best = None
            for h in hl[1:]:
                w = WCS(h.header)
                x, y = w.all_world2pix(ra.ravel(), dec.ravel(), 0)
                ny, nx = h.data.shape
                ok = (x > 0) & (x < nx - 1) & (y > 0) & (y < ny - 1)
                if best is None or ok.sum() > best[0]:
                    best = (ok.sum(), h, w)
            _, h, w = best
            data = h.data.astype(float)
            bkg = sep.Background(np.ascontiguousarray(data))
            sub = data - bkg.back()
            # WCS shift against Gaia: detect, match within 1.5"
            obj = sep.extract(np.ascontiguousarray(sub), 10, err=bkg.globalrms, minarea=8)
            ora, ode = w.all_pix2world(obj["x"], obj["y"], 0)
            dx = dy = 0.0
            if len(gra) > 3 and len(obj) > 3:
                from scipy.spatial import cKDTree
                tr = cKDTree(np.c_[gra * np.cos(np.radians(de0)), gde])
                dd, ii = tr.query(np.c_[ora * np.cos(np.radians(de0)), ode], distance_upper_bound=1.5 / 3600)
                m = np.isfinite(dd)
                if m.sum() >= 3:
                    dx = float(np.median(gra[ii[m]] - ora[m]))
                    dy = float(np.median(gde[ii[m]] - ode[m]))
            x, y = w.all_world2pix((ra - dx).ravel(), (dec - dy).ravel(), 0)
            zp = float(hl[0].header.get("MAGZERO") or h.header.get("MAGZERO") or e["magzero"])
            scale = 10 ** (-0.4 * (zp - 30.0))          # -> counts at ZP 30
            if e["band"] == "i":
                scale *= 10 ** (-0.4 * 0.25)            # i -> r for an r-i = 0.25 body
            img = map_coordinates(sub, [y, x], order=1, cval=np.nan).reshape(npx, npx) * scale
            rms = bkg.globalrms * scale
            night = "1231" if e["obj"] == "P5_color" else "1230"
            fw = float(h.header.get("FWHM", 4.0))      # px
            nights.setdefault(night, []).append(dict(img=img, rms=rms, fwhm=fw * 0.263, key=e["key"], band=e["band"],
                                                     shift_mas=(dx * 3600e3 * np.cos(np.radians(de0)), dy * 3600e3),
                                                     n_gaia=int(m.sum()) if len(gra) > 3 and len(obj) > 3 else 0))
        res = {}
        for night, fr in nights.items():
            w8 = np.array([1 / f["rms"] ** 2 for f in fr])
            st = np.nansum([f["img"] * wi for f, wi in zip(fr, w8)], 0) / w8.sum()
            sig = 1 / np.sqrt(w8.sum())
            fwhm = float(np.median([f["fwhm"] for f in fr]))
            np.save(os.path.join(D, f"stack_{n}_{night}.npy"), st)
            res[night] = dict(sig=float(sig), fwhm=fwhm, frames=[dict(key=f["key"], band=f["band"],
                              shift_mas=[round(v, 1) for v in f["shift_mas"]], n_gaia=f["n_gaia"]) for f in fr])
            log(n, night, len(fr), "frames, fwhm", round(fwhm, 2), "shifts", [f["shift_mas"] for f in fr][:2])
        out[n] = dict(centre=[ra0, de0], npx=npx, nights=res)
    json.dump(out, open(os.path.join(D, "stacks.json"), "w"), indent=1)


def ls_cutout(ra0, de0, npx, band):
    """Legacy Survey DR10 cutout resampled onto our grid (static-source check)."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    p = os.path.join(D, f"ls_{ra0:.5f}_{de0:.5f}_{band}.fits")
    if not os.path.exists(p):
        size = min(3000, int(npx * PIX / 0.262) + 40)
        url = (f"https://www.legacysurvey.org/viewer/fits-cutout?ra={ra0:.6f}&dec={de0:.6f}&layer=ls-dr10"
               f"&pixscale=0.262&bands={band}&size={size}")
        raw = urllib.request.urlopen(url, timeout=300).read()
        open(p, "wb").write(raw)
    h = fits.open(p)[0]
    w = WCS(h.header).celestial
    gw = grid_wcs(ra0, de0, npx)
    yy, xx = np.mgrid[:npx, :npx]
    r, d = gw.all_pix2world(xx, yy, 0)
    x, y = w.all_world2pix(r, d, 0)
    return map_coordinates(np.squeeze(h.data).astype(float), [y, x], order=1, cval=np.nan)


def snr_map(img, fwhm_arcsec):
    from scipy.ndimage import convolve
    s = fwhm_arcsec / 2.3548 / PIX
    r = int(np.ceil(3 * s))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    k = np.exp(-(xx ** 2 + yy ** 2) / (2 * s * s))
    k /= k.sum()
    im = np.nan_to_num(img)
    c = convolve(im, k, mode="constant")
    flux = c / np.sum(k * k)                    # PSF-fit flux for a Gaussian PSF
    good = np.isfinite(img)
    core = c[good]
    sd = 1.4826 * np.median(np.abs(core - np.median(core)))
    snr = c / sd
    snr[~good] = np.nan
    return snr, flux


def local_max(snr, x, y, r=3):
    """Highest S/N within r px of (x, y) and its position."""
    xi, yi = int(round(x)), int(round(y))
    sub = snr[max(0, yi - r):yi + r + 1, max(0, xi - r):xi + r + 1]
    if sub.size == 0 or not np.isfinite(sub).any():
        return np.nan, x, y
    k = np.nanargmax(sub)
    dy, dx = np.unravel_index(k, sub.shape)
    return float(sub[dy, dx]), float(max(0, xi - r) + dx), float(max(0, yi - r) + dy)


def cmd_analyse():
    P = json.load(open(os.path.join(D, "predict.json")))
    S = json.load(open(os.path.join(D, "stacks.json")))
    rng = np.random.default_rng(20261210)
    out = {}
    for n, t in P["targets"].items():
        s = S[n]
        npx = s["npx"]
        ra0, de0 = s["centre"]
        gw = grid_wcs(ra0, de0, npx)
        st = np.load(os.path.join(D, f"stack_{n}_1231.npy"))
        snr, flux = snr_map(st, s["nights"]["1231"]["fwhm"])
        lsn = {}
        for b in ("r", "i"):
            try:
                lim = ls_cutout(ra0, de0, npx, b)
                lsn[b] = snr_map(lim, 1.3)[0]
            except Exception as ex:     # noqa: BLE001
                log("LS cutout failed", n, b, ex)
        L = t["line"]
        lx, ly = gw.all_world2pix([q["ra"] for q in L], [q["dec"] for q in L], 0)
        prof = []
        for q, x, y in zip(L, lx, ly):
            v, px, py = local_max(snr, x, y, r=2)
            static = any(np.isfinite(m[int(round(py)), int(round(px))]) and m[int(round(py)), int(round(px))] >= 3
                         for m in lsn.values()) if np.isfinite(v) else False
            prof.append(dict(delta=q["delta"], snr=v, x=px, y=py, static=bool(static)))
        dist = t.get("dist")
        win = (dist[1], dist[2]) if dist else (15, 150)
        win2 = ((dist[0] - 2 * (dist[0] - dist[1])), dist[0] + 2 * (dist[2] - dist[0])) if dist else win
        cand = [q for q in prof if win2[0] <= q["delta"] <= win2[1] and np.isfinite(q["snr"]) and not q["static"]]
        pk = max(cand, key=lambda q: q["snr"]) if cand else None
        res = dict(name=n, ident=t["ident"], vis=t["vis"], dist=dist, window_1sig=win, window_2sig=win2,
                   horizons=t["horizons"], profile=prof, peak=None)
        if pk:
            pra, pde = gw.all_pix2world(pk["x"], pk["y"], 0)
            F = flux[int(round(pk["y"])), int(round(pk["x"]))]
            res["peak"] = dict(pk, ra=float(pra), dec=float(pde), r_mag=float(30 - 2.5 * np.log10(F)) if F > 0 else None)
            if t["horizons"]:
                h = t["horizons"]
                res["peak"]["off_horizons_arcsec"] = float(np.hypot((pra - h["ra"]) * np.cos(np.radians(h["dec"])),
                                                                    pde - h["dec"]) * 3600)
            # random shifted copies of the same window: how often does a blank line give such a peak?
            seg = [(x, y) for q, x, y in zip(L, lx, ly) if win2[0] <= q["delta"] <= win2[1]]
            fake = []
            for _ in range(60):
                r_, a_ = rng.uniform(20, 70) / PIX, rng.uniform(0, 2 * np.pi)
                ox, oy = r_ * np.cos(a_), r_ * np.sin(a_)
                best = -np.inf
                for x, y in seg:
                    v, px, py = local_max(snr, x + ox, y + oy, r=2)
                    if not np.isfinite(v):
                        continue
                    stc = any(np.isfinite(m[int(round(py)), int(round(px))]) and m[int(round(py)), int(round(px))] >= 3
                              for m in lsn.values())
                    if not stc:
                        best = max(best, v)
                if np.isfinite(best):
                    fake.append(best)
            res["fake_max"] = fake
            res["fap"] = float(np.mean(np.array(fake) >= pk["snr"])) if fake else None
        out[n] = res
        log(n, t["ident"], "window", [round(w, 1) for w in win2], "peak", res["peak"] and {k: res["peak"][k] for k in
            ("delta", "snr", "r_mag")}, "fap", res.get("fap"), "off_hz", res["peak"] and res["peak"].get("off_horizons_arcsec"))
    json.dump(out, open(os.path.join(D, "analyse.json"), "w"), indent=1, default=float)


def cmd_plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.io import fits
    from astropy.wcs import WCS
    from common import stack_cutout
    A = json.load(open(os.path.join(D, "analyse.json")))
    P = json.load(open(os.path.join(D, "predict.json")))
    S = json.load(open(os.path.join(D, "stacks.json")))
    TR = {t["name"]: t for t in load("phase1_tracks.json")["tracks"]}
    names = list(A)
    fig, axs = plt.subplots(len(names), 4, figsize=(15, 3.7 * len(names)),
                            gridspec_kw=dict(width_ratios=[1, 1, 1, 1.6]))
    BOX = 20.0     # arcsec half-size of the image panels
    for row, n in zip(axs, names):
        a, t, s = A[n], P["targets"][n], S[n]
        npx = s["npx"]
        gw = grid_wcs(*s["centre"], npx)
        title = f"{n}  " + (f"= {a['ident']} (known)" if a["ident"] else "(candidate)") + f"   VIS {a['vis']:.2f}"
        pk = a["peak"]
        cra, cde = (pk["ra"], pk["dec"]) if pk else tuple(s["centre"])
        # --- Euclid VIS stamp at the epoch nearest to the DECam time
        d0 = min(TR[n]["dets"], key=lambda d: abs(d["jd"] - P["t_ref"]))
        try:
            img, x0, y0, hdr, xf, yf = stack_cutout(d0["obs"], d0["ra"], d0["dec"], half=40)
            v = np.nanpercentile(img, [5, 99.5])
            row[0].imshow(img, origin="lower", cmap="gray_r", vmin=v[0], vmax=v[1])
            wv = WCS(fits.Header.fromstring(hdr))
            px, py = wv.all_world2pix(d0["ra"], d0["dec"], 0)
            row[0].add_patch(plt.Circle((px - x0, py - y0), 6, fill=False, color="tab:orange", lw=1.5))
        except Exception as ex:   # noqa: BLE001
            row[0].text(0.5, 0.5, str(ex)[:40], transform=row[0].transAxes, ha="center")
        row[0].set_title(f"Euclid VIS  {(P['t_ref'] - d0['jd']) * 24:+.1f} h before DECam", fontsize=9)
        row[0].set_xticks([]); row[0].set_yticks([])
        row[0].set_ylabel(title, fontsize=10)
        # --- DECam r+i and LS DR10, centred on the peak (or the line centre)
        cx, cy = gw.all_world2pix(cra, cde, 0)
        h = BOX / PIX
        st = np.load(os.path.join(D, f"stack_{n}_1231.npy"))
        lsr = ls_cutout(*s["centre"], npx, "r")
        L = t["line"]
        lx, ly = gw.all_world2pix([q["ra"] for q in L], [q["dec"] for q in L], 0)
        dl = np.array([q["delta"] for q in L])
        for ax, im, lab in ((row[1], st, "DECam r+i, 2023-12-31 01:20–01:46 UT"), (row[2], lsr, "Legacy Survey DR10 r (static sky)")):
            cut = im[int(cy - h):int(cy + h), int(cx - h):int(cx + h)]
            v = np.nanpercentile(cut, [5, 99.5])
            ax.imshow(im, origin="lower", cmap="gray_r", vmin=v[0], vmax=v[1])
            ax.set_xlim(cx - h, cx + h); ax.set_ylim(cy - h, cy + h)
            ax.plot(lx, ly, color="tab:blue", lw=0.8, alpha=0.7)
            w2 = (dl >= a["window_2sig"][0]) & (dl <= a["window_2sig"][1])
            w1 = (dl >= a["window_1sig"][0]) & (dl <= a["window_1sig"][1])
            ax.plot(lx[w2], ly[w2], color="tab:blue", lw=2.2, alpha=0.6)
            ax.plot(lx[w1], ly[w1], color="tab:blue", lw=4, alpha=0.8)
            for D_ in (20, 30, 40, 60, 100):
                k = int(np.argmin(abs(dl - D_)))
                if abs(lx[k] - cx) < h and abs(ly[k] - cy) < h:
                    ax.text(lx[k], ly[k] + 4, f"{D_}", color="tab:blue", fontsize=7, ha="center")
            if pk:
                ax.add_patch(plt.Circle((pk["x"], pk["y"]), 7, fill=False, color="tab:orange", lw=1.5))
            if a["horizons"]:
                hx, hy = gw.all_world2pix(a["horizons"]["ra"], a["horizons"]["dec"], 0)
                ax.plot(hx, hy, "+", color="tab:red", ms=14, mew=1.5)
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_title(lab, fontsize=9)
        # --- S/N along the line
        ax = row[3]
        prof = a["profile"]
        dd = np.array([q["delta"] for q in prof]); ss = np.array([q["snr"] for q in prof], float)
        stc = np.array([q["static"] for q in prof])
        ax.plot(dd, ss, color="0.4", lw=1)
        ax.plot(dd[stc], ss[stc], "x", color="0.6", ms=4, label="static source (LS DR10)")
        ax.axvspan(*a["window_2sig"], color="tab:blue", alpha=0.08)
        ax.axvspan(*a["window_1sig"], color="tab:blue", alpha=0.18, label="Euclid-only distance (1σ, 2σ)")
        ax.axhline(5, ls="--", color="0.5", lw=0.8)
        if a["horizons"]:
            ax.axvline(a["horizons"]["delta"], color="tab:red", ls=":", label="Horizons distance")
        if pk:
            ax.plot(pk["delta"], pk["snr"], "o", color="tab:orange", ms=8,
                    label=f"peak: {pk['delta']:.1f} AU, S/N {pk['snr']:.1f}, r≈{pk['r_mag']:.2f}")
            if a.get("fake_max"):
                ax.text(0.98, 0.95, f"blank windows with a peak this strong: {a['fap'] * 100:.0f}% ({len(a['fake_max'])})",
                        transform=ax.transAxes, ha="right", va="top", fontsize=8)
        ax.set_xscale("log"); ax.set_xlim(10, 200)
        ax.set_xlabel("trial distance Δ (AU)"); ax.set_ylabel("DECam r+i S/N on the line")
        ax.legend(fontsize=7, loc="upper left")
    fig.suptitle("Euclid track + one DECam night: are they there?  (blue line: where the body must be for each "
                 "distance; red +: Horizons; orange: highest non-static peak)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = os.path.join(os.path.dirname(D.rstrip("/")), "..", "..", "figures", "p1_decam_pilot.png")
    fig.savefig(os.path.normpath(out), dpi=110)
    log("wrote", os.path.normpath(out))


if __name__ == "__main__":
    dict(predict=cmd_predict, ccds=cmd_ccds, fetch=cmd_fetch, stack=cmd_stack, analyse=cmd_analyse,
         plot=cmd_plot)[sys.argv[1]]()
