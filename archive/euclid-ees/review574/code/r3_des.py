"""R3/R4 (zero-trust review of P1-574): DES pixels re-measured with code written independently of Codex.

Idea: do NOT start from Codex's positions. Take the orbit fitted to 2020 (Subaru, claimed) + 2023 (ours), build
its line of variations (LOV, the 1-D family of orbits that fit those data almost equally well), and scan the DES
exposures of each season blind along that line.  A real object gives a peak in every season at the SAME LOV
parameter s; random peaks do not line up.  Blanks: the same scan with the whole track shifted on the sky.

usage: python3 r3_des.py lov      # LOV orbits (constrained refits) -> results/r3_lov.json
       python3 r3_des.py find     # archive metadata: DES instcal exposures + CCD that touch the LOV window
       python3 r3_des.py fetch    # image + dqmask HDUs of those CCDs (pixels; run after protocol commit)
       python3 r3_des.py scan     # forced PSF photometry along the LOV, template from other nights, blanks
"""
import concurrent.futures as cf
import json
import os
import sys
import urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r2_orbit as R    # noqa: E402

RES = R.RES
WORK = os.environ.get("R3WORK", "/tmp/claude-0/s/012846027052/scratchpad/r574/des")
os.makedirs(WORK, exist_ok=True)
HOST = "https://astroarchive.noirlab.edu"
PIX = 0.263
TRAIN = ["2020", "2020-10-14", "2023"]
S_MAX = 4.0             # LOV half-width in sigma (Codex window: 3.44 sigma)
SEASONS = {"2013": ("2013-08-01", "2014-02-28"), "2014": ("2014-08-01", "2015-02-28"),
           "2015": ("2015-08-01", "2016-02-28"), "2016": ("2016-08-01", "2017-02-28"),
           "2017": ("2017-08-01", "2018-02-28"), "2018": ("2018-08-01", "2019-02-28")}
R_MAG = 24.36           # Codex's r estimate; used only for the a-priori depth number
SEED = 20261214
RULE = os.environ.get("R3RULE", "A1")       # FROZEN: other-night template required; A1: LS DR10 veto (amendment)
NMGY = 10 ** (0.4 * (30 - 22.5))            # LS nanomaggy in our zp=30 units


def jload(p):
    return json.load(open(p))


# ----------------------------------------------------------------------------------------------- LOV
def cmd_lov():
    obs = jload(os.path.join(RES, "r2_obs.json"))
    t0 = jload(os.path.join(RES, "r2_orbit.json"))["t0_tdb"]
    tests = jload(os.path.join(RES, "r2_orbit.json"))["tests"]
    x0 = np.array([t for t in tests if sorted(t["train"]) == sorted(TRAIN)][0]["state"])
    tr = [o for o in obs if o["epoch"] in TRAIN]
    x0, cov, c2, dof = R.fit(tr, t0, x0)
    w, V = np.linalg.eigh(cov)
    v1 = V[:, -1] * np.sqrt(w[-1])
    print("chi2", c2, dof, "sigma ratios", np.sqrt(w[::-1] / w[-1])[:3])
    from scipy.optimize import least_squares
    rest = V[:, :-1] * np.sqrt(w[:-1])
    nodes = np.arange(-S_MAX - 0.5, S_MAX + 0.51, 0.25)
    states, chis = [], []
    y = np.zeros(5)
    for sgn in (+1, -1):
        y = np.zeros(5)
        for s in (nodes[nodes >= 0] if sgn > 0 else nodes[nodes < 0][::-1]):
            f = lambda yy: R.resid(x0 + s * v1 + rest @ yy, t0, tr)
            r = least_squares(f, y, method="lm", max_nfev=200)
            y = r.x
            states.append((s, (x0 + s * v1 + rest @ y).tolist()))
            chis.append((s, float(np.sum(r.fun ** 2))))
    states.sort()
    chis.sort()
    for s, c in chis[::4]:
        print(f"  s={s:+.2f}  chi2={c:.2f}  dchi2={c - c2:.2f}")
    json.dump(dict(t0=t0, train=TRAIN, chi2_best=c2, dof=dof, nodes=[s for s, _ in states],
                   states=[x for _, x in states], chi2=[c for _, c in chis]),
              open(os.path.join(RES, "r3_lov.json"), "w"), indent=1)


def lov_predict(jds, site="decam"):
    """RA, Dec (deg) at each node for each TDB jd -> arrays [node, time]."""
    L = jload(os.path.join(RES, "r3_lov.json"))
    O = R.vectors("0", R.SITE[site], jds)
    obs = [dict(tdb=j, obs_xyz=(-o[:3]).tolist()) for j, o in zip(jds, O)]
    ra = np.zeros((len(L["nodes"]), len(jds)))
    de = np.zeros_like(ra)
    for k, x in enumerate(L["states"]):
        ra[k], de[k], _ = R.predict(np.array(x), L["t0"], obs)
    R.save_cache()
    return np.array(L["nodes"]), ra, de


# ----------------------------------------------------------------------------------------------- archive
def post(q):
    req = urllib.request.Request(f"{HOST}/api/adv_search/find/?limit=0", data=json.dumps(q).encode(),
                                 headers={"Content-Type": "application/json"})
    for k in range(5):
        try:
            return json.load(urllib.request.urlopen(req, timeout=180))
        except Exception as ex:     # noqa: BLE001
            print("archive retry", k, ex)
    raise RuntimeError("archive")


def headers(md5):
    p = os.path.join(WORK, f"hdr_{md5}.json")
    if not os.path.exists(p):
        for k in range(5):
            try:
                raw = urllib.request.urlopen(f"{HOST}/api/header/{md5}/?format=json", timeout=300).read()
                open(p, "wb").write(raw)
                break
            except Exception as ex:     # noqa: BLE001
                print("header retry", k, ex)
    return jload(p)


def ccd_wcs(md5):
    from astropy.io import fits
    from astropy.wcs import WCS
    out = []
    for k, h in enumerate(headers(md5)):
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


def cmd_find():
    fields = ["archive_filename", "md5sum", "dateobs_center", "caldat", "ra_center", "dec_center", "proposal",
              "exposure", "ifilter", "prod_type", "proc_type", "OBJECT"]
    out = {"queries": [], "exposures": []}
    for season, (d0, d1) in SEASONS.items():
        # rough window: LOV at the season middle, +-2 deg
        from astropy.time import Time
        mid = Time(d0).jd + 75
        s, ra, de = lov_predict([mid])
        lo_ra, hi_ra = ra.min() - 2.5, ra.max() + 2.5
        lo_de, hi_de = de.min() - 2.0, de.max() + 2.0
        q = dict(outfields=fields, search=[["caldat", d0, d1], ["instrument", "decam"], ["proc_type", "instcal"],
                                           ["ra_center", lo_ra, hi_ra], ["dec_center", lo_de, hi_de],
                                           ["exposure", 30, 400]])
        rows = post(q)[1:]
        out["queries"].append(dict(season=season, query=q, n_rows=len(rows)))
        img = [r for r in rows if r["prod_type"] == "image" and r["ifilter"][:1] in "gri"]
        dqm = {}
        for r in rows:
            if r["prod_type"] == "dqmask":
                dqm.setdefault(r["dateobs_center"], []).append(r)
        if not img:
            print(season, "no images")
            continue
        from astropy.time import Time as T
        jd = [float(T(r["dateobs_center"].replace("Z", ""), scale="utc").tdb.jd) for r in img]
        s, ra, de = lov_predict(jd)
        hit = 0
        pre = [i for i, r in enumerate(img) if np.hypot((ra[:, i] - r["ra_center"]) * np.cos(np.radians(r["dec_center"])),
                                                        de[:, i] - r["dec_center"]).min() <= 1.2]
        print(season, "pre-cut", len(pre), "of", len(img), flush=True)
        with cf.ThreadPoolExecutor(8) as ex:
            list(ex.map(lambda i: headers(img[i]["md5sum"]), pre))
        for i, r in enumerate(img):
            # cheap pre-cut on the exposure centre (DECam radius ~1.1 deg)
            dd = np.hypot((ra[:, i] - r["ra_center"]) * np.cos(np.radians(r["dec_center"])), de[:, i] - r["dec_center"])
            if dd.min() > 1.2:
                continue
            ccds = []
            for k, name, w, nx, ny in ccd_wcs(r["md5sum"]):
                x, y = w.all_world2pix(ra[:, i], de[:, i], 0)
                inside = (x > 20) & (x < nx - 20) & (y > 20) & (y < ny - 20) & (np.abs(s) <= S_MAX + 0.25)
                if inside.any():
                    ccds.append(dict(hdu=k, ext=name, s_lo=float(s[inside].min()), s_hi=float(s[inside].max())))
            if not ccds:
                continue
            ver = os.path.basename(r["archive_filename"]).rsplit("_", 1)[-1].split(".")[0]
            m = [d for d in dqm.get(r["dateobs_center"], [])
                 if os.path.basename(d["archive_filename"]).rsplit("_", 1)[-1].split(".")[0] == ver]
            hit += 1
            out["exposures"].append(dict(season=season, md5=r["md5sum"], file=os.path.basename(r["archive_filename"]),
                                         dq_md5=m[0]["md5sum"] if m else None, utc=r["dateobs_center"], caldat=r["caldat"],
                                         band=r["ifilter"][:1], exptime=r["exposure"], proposal=r["proposal"],
                                         object=r.get("OBJECT"), tdb=jd[i], ccds=ccds))
        print(season, len(rows), "rows", len(img), "images", hit, "on the LOV window")
    json.dump(out, open(os.path.join(RES, "r3_des_exposures.json"), "w"), indent=1)


# ----------------------------------------------------------------------------------------------- pixels
def cmd_fetch():
    E = jload(os.path.join(RES, "r3_des_exposures.json"))["exposures"]

    def one(job):
        md5, hd, tag = job
        p = os.path.join(WORK, f"{tag}_{md5}.fits")
        if os.path.exists(p):
            return tag, md5, "cached"
        url = f"{HOST}/api/retrieve/{md5}/?hdus=" + ",".join(str(h) for h in [0] + hd)
        for k in range(5):
            try:
                raw = urllib.request.urlopen(url, timeout=900).read()
                open(p + ".tmp", "wb").write(raw)
                os.replace(p + ".tmp", p)
                return tag, md5, len(raw)
            except Exception as ex:     # noqa: BLE001
                print("retry", k, md5, ex)
        return tag, md5, None
    jobs = []
    for e in E:
        hd = sorted({c["hdu"] for c in e["ccds"]})
        jobs.append((e["md5"], hd, "img"))
        if e["dq_md5"]:
            jobs.append((e["dq_md5"], hd, "dq"))
    with cf.ThreadPoolExecutor(6) as ex:
        for r in ex.map(one, jobs):
            print(*r, flush=True)



# ----------------------------------------------------------------------------------------------- wrong orbits (R4)
WRONG = {"E3": (3.0, 0.0), "W3": (-3.0, 0.0), "N3": (0.0, 3.0), "S3": (0.0, -3.0)}


def cmd_lov_wrong():
    """Shift the four 2020 Subaru nights by a fixed sky offset and rebuild the LOV (a self-consistent but wrong orbit)."""
    global RES_LOV
    import copy
    obs0 = jload(os.path.join(RES, "r2_obs.json"))
    for tag, (dE, dN) in WRONG.items():
        obs = copy.deepcopy(obs0)
        for o in obs:
            if o["epoch"] in ("2020", "2020-10-14"):
                o["ra"] += dE / 3600 / np.cos(np.radians(o["dec"]))
                o["dec"] += dN / 3600
        json.dump(obs, open(os.path.join(WORK, f"obs_{tag}.json"), "w"))
        build_lov(obs, os.path.join(RES, f"r3_lov_{tag}.json"))


def build_lov(obs, out):
    from scipy.optimize import least_squares
    t0 = jload(os.path.join(RES, "r2_orbit.json"))["t0_tdb"]
    tests = jload(os.path.join(RES, "r2_orbit.json"))["tests"]
    x0 = np.array([t for t in tests if sorted(t["train"]) == sorted(TRAIN)][0]["state"])
    tr = [o for o in obs if o["epoch"] in TRAIN]
    x0, cov, c2, dof = R.fit(tr, t0, x0)
    x0, cov, c2, dof = R.fit(tr, t0, x0)
    w, V = np.linalg.eigh(cov)
    v1 = V[:, -1] * np.sqrt(w[-1])
    rest = V[:, :-1] * np.sqrt(w[:-1])
    nodes = np.arange(-S_MAX - 0.5, S_MAX + 0.51, 0.25)
    states, chis = [], []
    for sgn in (+1, -1):
        y = np.zeros(5)
        for s in (nodes[nodes >= 0] if sgn > 0 else nodes[nodes < 0][::-1]):
            r = least_squares(lambda yy: R.resid(x0 + s * v1 + rest @ yy, t0, tr), y, method="lm", max_nfev=200)
            y = r.x
            states.append((s, (x0 + s * v1 + rest @ y).tolist()))
            chis.append((s, float(np.sum(r.fun ** 2))))
    states.sort(); chis.sort()
    print(os.path.basename(out), "chi2", round(c2, 2), dof, "elements", R.elements(x0))
    json.dump(dict(t0=t0, train=TRAIN, chi2_best=c2, dof=dof, nodes=[s for s, _ in states],
                   states=[x for _, x in states], chi2=[c for _, c in chis]), open(out, "w"), indent=1)


def lov_track(lovfile, jds, site="decam"):
    L = jload(lovfile)
    O = R.vectors("0", R.SITE[site], jds)
    obs = [dict(tdb=j, obs_xyz=(-o[:3]).tolist()) for j, o in zip(jds, O)]
    ra = np.zeros((len(L["nodes"]), len(jds)))
    de = np.zeros_like(ra)
    for k, x in enumerate(L["states"]):
        ra[k], de[k], _ = R.predict(np.array(x), L["t0"], obs)
    R.save_cache()
    return np.array(L["nodes"]), ra, de


# ----------------------------------------------------------------------------------------------- calibration
def gaia(ra, dec, r_deg, epoch_yr):
    p = os.path.join(WORK, f"gaia_{ra:.3f}_{dec:.3f}.json")
    if not os.path.exists(p):
        sys.path.insert(0, os.path.join(R.EE, "pipeline"))
        from common import tap
        q = (f"SELECT ra, dec, pmra, pmdec FROM gaiadr3.gaia_source WHERE "
             f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r_deg})) AND phot_g_mean_mag < 20.5")
        rows = tap(q, url="https://gea.esac.esa.int/tap-server/tap/sync")
        f = lambda v: float(v) if v not in ("", None) else 0.0
        json.dump([[f(r["ra"]), f(r["dec"]), f(r["pmra"]), f(r["pmdec"])] for r in rows], open(p, "w"))
    G = np.array(jload(p))
    dt = epoch_yr - 2016.0
    return np.c_[G[:, 0] + G[:, 2] / 3.6e6 / np.cos(np.radians(G[:, 1])) * dt, G[:, 1] + G[:, 3] / 3.6e6 * dt]


class Chip:
    """One calibrated CCD: background-subtracted pixels in r-equivalent zp=30 flux units, mask, WCS+Gaia shift."""

    def __init__(self, e, ext):
        import sep
        from astropy.io import fits
        from astropy.wcs import WCS
        from scipy.spatial import cKDTree
        hl = fits.open(os.path.join(WORK, f"img_{e['md5']}.fits"))
        h = hl[ext]
        data = np.ascontiguousarray(h.data.astype(np.float32))
        bad = ~np.isfinite(data)
        if e["dq_md5"] and os.path.exists(os.path.join(WORK, f"dq_{e['dq_md5']}.fits")):
            bad |= fits.open(os.path.join(WORK, f"dq_{e['dq_md5']}.fits"))[ext].data > 0
        data[bad] = 0
        bkg = sep.Background(data, mask=bad)
        sub = data - bkg.back()
        self.rms0 = float(bkg.globalrms)
        w = WCS(h.header)
        ny, nx = sub.shape
        rc, dc = w.all_pix2world(nx / 2, ny / 2, 0)
        yr = 2000 + (e["tdb"] - 2451545.0) / 365.25
        G = gaia(round(float(rc), 3), round(float(dc), 3), 0.17, yr)
        obj = sep.extract(sub, 10, err=self.rms0, mask=bad, minarea=8)
        ora, ode = w.all_pix2world(obj["x"], obj["y"], 0)
        self.dx = self.dy = 0.0
        self.ngaia = 0
        if len(G) > 3 and len(obj) > 3:
            cd = np.cos(np.radians(float(dc)))
            tr = cKDTree(np.c_[G[:, 0] * cd, G[:, 1]])
            dd, ii = tr.query(np.c_[ora * cd, ode], distance_upper_bound=1.5 / 3600)
            m = np.isfinite(dd)
            self.ngaia = int(m.sum())
            if self.ngaia >= 3:
                self.dx = float(np.median(G[ii[m], 0] - ora[m]))
                self.dy = float(np.median(G[ii[m], 1] - ode[m]))
        zp = hl[0].header.get("MAGZERO") or h.header.get("MAGZERO") or hl[0].header.get("MAGZPT")
        self.zp = float(zp) if zp else np.nan
        col = {"r": 0.0, "i": -0.25, "g": 0.6}[e["band"]]     # m_r = m_band + (r - band)
        scale = 10 ** (-0.4 * (self.zp - 30.0)) * 10 ** (-0.4 * col)
        self.img = sub * scale
        self.rms = self.rms0 * scale
        self.bad = bad
        self.w = w
        fw = h.header.get("FWHM") or hl[0].header.get("FWHM")
        self.fwhm_px = float(fw) if fw else 4.5
        self.nx, self.ny = nx, ny

    def phot(self, ra, dec):
        """Gaussian-PSF forced flux and sigma at sky positions (arrays). NaN where off-chip or masked."""
        x, y = self.w.all_world2pix(np.asarray(ra) - self.dx, np.asarray(dec) - self.dy, 0)
        H = 6
        sg = self.fwhm_px / 2.355
        ok = (x > H + 1) & (x < self.nx - H - 2) & (y > H + 1) & (y < self.ny - H - 2) & np.isfinite(x)
        f = np.full(len(x), np.nan)
        e = np.full(len(x), np.nan)
        if not ok.any():
            return f, e
        xi = np.round(x[ok]).astype(int); yi = np.round(y[ok]).astype(int)
        oy, ox = np.mgrid[-H:H + 1, -H:H + 1]
        X = xi[:, None, None] + ox; Y = yi[:, None, None] + oy
        P = np.exp(-((X - x[ok][:, None, None]) ** 2 + (Y - y[ok][:, None, None]) ** 2) / (2 * sg * sg))
        D = self.img[Y, X]
        B = self.bad[Y, X]
        rr = np.hypot(X - x[ok][:, None, None], Y - y[ok][:, None, None])
        badnear = (B & (rr < self.fwhm_px)).any(axis=(1, 2))
        P = np.where(B, 0, P)
        s2 = (P * P).sum(axis=(1, 2))
        ff = (P * D).sum(axis=(1, 2)) / s2
        ee = self.rms / np.sqrt(s2)
        ff[badnear] = np.nan
        f[ok] = ff; e[ok] = ee
        return f, e


# ----------------------------------------------------------------------------------------------- scan
def load_chips(season):
    E = [e for e in jload(os.path.join(RES, "r3_des_exposures.json"))["exposures"] if e["season"] == season]
    chips = []
    for e in E:
        for c in e["ccds"]:
            try:
                chips.append((e, Chip(e, c["ext"])))
            except Exception as ex:     # noqa: BLE001
                print("chip fail", e["file"], c["ext"], ex)
    return chips


_BRICKS = None


def ls_query(ralo, rahi, declo, dechi):
    """LS DR10 south tractor sources (ra, dec, flux_r, flux_i) in a box, from per-brick catalogue files
    (the Data Lab TAP service was down with connection-pool errors)."""
    global _BRICKS
    from astropy.io import fits
    if _BRICKS is None:
        bp = os.path.join(os.path.dirname(WORK), "survey-bricks.fits.gz")
        if not os.path.exists(bp):
            urllib.request.urlretrieve("https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/survey-bricks.fits.gz", bp)
        _BRICKS = fits.getdata(bp)
    B = _BRICKS
    sel = (B["ra2"] > ralo) & (B["ra1"] < rahi) & (B["dec2"] > declo) & (B["dec1"] < dechi)
    out = []
    for name in B["brickname"][sel]:
        name = name.strip() if isinstance(name, str) else name.decode().strip()
        cp = os.path.join(WORK, f"lsb_{name}.npy")
        if not os.path.exists(cp):
            url = f"https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/{name[:3]}/tractor-{name}.fits"
            tmp = os.path.join(WORK, f"lsb_{name}.fits")
            for k in range(5):
                try:
                    urllib.request.urlretrieve(url, tmp)
                    break
                except Exception as ex:     # noqa: BLE001
                    if "404" in str(ex):
                        np.save(cp, np.zeros((0, 4)))
                        tmp = None
                        break
                    print("brick retry", k, name, ex)
            if tmp:
                d = fits.getdata(tmp)
                keep = d["brick_primary"] & ((d["flux_r"] > 0.24) | (d["flux_i"] > 0.3))
                np.save(cp, np.c_[d["ra"][keep], d["dec"][keep], d["flux_r"][keep], d["flux_i"][keep]])
                os.remove(tmp)
        out.append(np.load(cp))
    return np.concatenate(out) if out else np.zeros((0, 4))


class LSVeto:
    def __init__(self, RA, DE, margin_as=170.0):
        from scipy.spatial import cKDTree
        ra = RA.ravel(); de = DE.ravel()
        m = margin_as / 3600
        cd = np.cos(np.radians(np.median(de)))
        boxes = []
        # tile the union of tracks with 0.1-deg boxes that contain track points
        keys = set(zip(np.floor(ra / 0.1).astype(int), np.floor(de / 0.1).astype(int)))
        for i, j in keys:
            boxes.append((round(i * 0.1 - m / cd, 4), round((i + 1) * 0.1 + m / cd, 4), round(j * 0.1 - m, 4), round((j + 1) * 0.1 + m, 4)))
        cats = [ls_query(*b) for b in sorted(boxes)]
        C = np.unique(np.concatenate(cats), axis=0) if cats else np.zeros((0, 4))
        self.cd = cd
        rmag = 22.5 - 2.5 * np.log10(np.clip(C[:, 2], 1e-6, None))
        imag = 22.5 - 2.5 * np.log10(np.clip(C[:, 3], 1e-6, None))
        faint = (rmag < 25.5) | (imag < 25.2)
        bright = rmag < 20.0
        self.tf = cKDTree(np.c_[C[faint, 0] * cd, C[faint, 1]])
        self.tb = cKDTree(np.c_[C[bright, 0] * cd, C[bright, 1]])
        self.n = (int(faint.sum()), int(bright.sum()))

    def bad(self, ra, dec):
        X = np.c_[ra * self.cd, dec]
        a = np.isfinite(self.tf.query(X, distance_upper_bound=1.5 / 3600)[0]) if self.tf.n else np.zeros(len(X), bool)
        b = np.isfinite(self.tb.query(X, distance_upper_bound=5.0 / 3600)[0]) if self.tb.n else np.zeros(len(X), bool)
        return a | b


def season_curve(chips, ra, de, s, shift=(0.0, 0.0), veto=None):
    """ra/de: [n_s, n_exposure_index] fine-grid track for each chip's own exposure time.
    Returns S/N(s), flux(s), nights(s)."""
    n = len(chips)
    cosd = np.cos(np.radians(de))
    ra = ra + shift[0] / 3600 / cosd
    de = de + shift[1] / 3600
    # F[i][j] = flux of chip j at chip i's track
    num = np.zeros(len(s)); den = np.zeros(len(s))
    nights = [set() for _ in s]
    for i, (ei, ci) in enumerate(chips):
        fs, es = ci.phot(ra[:, i], de[:, i])
        if np.all(np.isnan(fs)):
            continue
        tf, te = [], []
        for j, (ej, cj) in enumerate(chips):
            if ej["caldat"] == ei["caldat"] or ej["band"] != ei["band"]:
                continue
            f, e = cj.phot(ra[:, i], de[:, i])
            tf.append(f); te.append(e)
        if not tf and RULE == "FROZEN":
            continue
        if tf:
            tf = np.array(tf); te = np.array(te)
            nt = np.sum(np.isfinite(tf), 0)
            with np.errstate(all="ignore"):
                tm = np.nanmedian(tf, 0)
                tv = np.nanmean(te ** 2, 0) * np.pi / 2 / np.maximum(nt, 1)
        else:
            nt = np.zeros(len(s), int); tm = np.full(len(s), np.nan); tv = np.full(len(s), np.nan)
        if RULE == "FROZEN":
            d = fs - tm
            v = es ** 2 + tv
            ok = np.isfinite(d) & np.isfinite(v) & (nt >= 1)
        else:
            has = nt >= 1
            d = np.where(has, fs - tm, fs)
            v = np.where(has, es ** 2 + tv, es ** 2)
            with np.errstate(all="ignore"):
                brightres = has & (np.abs(tm) / np.sqrt(tv) > 20)
            ok = np.isfinite(d) & np.isfinite(v) & ~brightres & ~veto.bad(ra[:, i], de[:, i])
        num[ok] += d[ok] / v[ok]; den[ok] += 1 / v[ok]
        for k in np.where(ok)[0]:
            nights[k].add(ei["caldat"])
    nn = np.array([len(q) for q in nights])
    with np.errstate(all="ignore"):
        snr = np.where((den > 0) & (nn >= 2), num / np.sqrt(den), np.nan)
        flux = np.where(den > 0, num / den, np.nan)
    return snr, flux, nn, den


def fine_track(lovfile, chips, ds_arcsec=0.12):
    from scipy.interpolate import CubicSpline
    jds = [e["tdb"] for e, _ in chips]
    s, ra, de = lov_track(lovfile, jds)
    ra = np.unwrap(np.radians(ra), axis=0)
    scale = np.max(np.hypot(np.diff(np.degrees(ra), axis=0) * np.cos(np.radians(de[:-1])), np.diff(de, axis=0)) * 3600 /
                   np.diff(s)[:, None])
    sf = np.arange(-S_MAX, S_MAX + 1e-9, ds_arcsec / scale)
    RA = np.degrees(CubicSpline(s, ra, axis=0)(sf)) % 360
    DE = CubicSpline(s, de, axis=0)(sf)
    return sf, RA, DE, float(scale)


def peak(snr, s, flux, fwhm_as, scale):
    if np.all(np.isnan(snr)):
        return None
    k = int(np.nanargmax(snr))
    sn = float(snr[k])
    return dict(s=float(s[k]), snr=sn, flux=float(flux[k]),
                rmag=float(30 - 2.5 * np.log10(flux[k])) if flux[k] > 0 else None,
                sig_s=float(fwhm_as / 2.355 / max(sn, 1) / scale))


def cmd_scan():
    lov = sys.argv[2] if len(sys.argv) > 2 else "true"
    lovfile = os.path.join(RES, "r3_lov.json" if lov == "true" else f"r3_lov_{lov}.json")
    nblank = int(os.environ.get("NBLANK", "200"))
    seasons = sorted({e["season"] for e in jload(os.path.join(RES, "r3_des_exposures.json"))["exposures"]})
    if os.environ.get("SEASONS"):
        seasons = [x for x in seasons if x in os.environ["SEASONS"].split(",")]
    rng = np.random.default_rng(SEED)
    ang = rng.uniform(0, 2 * np.pi, nblank); rad = rng.uniform(30, 150, nblank)
    shifts = [(0.0, 0.0)] + [(r * np.cos(a), r * np.sin(a)) for r, a in zip(rad, ang)]
    out = dict(lov=lov, rule=RULE, seasons={})
    curves = {}
    blank_curves = {}
    for se in seasons:
        chips = load_chips(se)
        if not chips:
            continue
        sf, RA, DE, scale = fine_track(lovfile, chips)
        fw = float(np.median([c.fwhm_px for _, c in chips])) * PIX
        veto = None
        if RULE != "FROZEN":
            cd = np.cos(np.radians(DE))
            pad = [RA + 155 / 3600 / cd * a for a in (-1, 0, 1)]
            veto = LSVeto(np.concatenate(pad), np.concatenate([DE + 155 / 3600 * b for b in (-1, 0, 1)]))
            print(se, "LS veto sources (faint, bright)", veto.n, flush=True)
        rec = dict(n_chips=len(chips), nights=sorted({e["caldat"] for e, _ in chips}), arcsec_per_sigma=scale, fwhm=fw,
                   chips=[dict(file=e["file"], band=e["band"], caldat=e["caldat"], zp=c.zp, ngaia=c.ngaia,
                               shift_mas=[round(c.dx * 3.6e6 * np.cos(np.radians(DE[0, 0])), 1), round(c.dy * 3.6e6, 1)],
                               depth5_r=float(30 - 2.5 * np.log10(5 * c.rms * np.sqrt(4 * np.pi * (c.fwhm_px / 2.355) ** 2))))
                          for e, c in chips], blanks=[])
        for b, sh in enumerate(shifts):
            snr, flux, nn, den = season_curve(chips, RA, DE, sf, sh, veto)
            pk = peak(snr, sf, flux, fw, scale)
            if b == 0:
                rec["peak"] = pk
                rec["frac_s_usable"] = float(np.mean(np.isfinite(snr)))
                curves[se] = dict(s=sf, snr=snr, den=den, num=np.nan_to_num(flux * den))
                # Codex claimed positions -> s, for comparison only (read AFTER the blind peak is recorded)
                print(se, "peak", pk, "usable", rec["frac_s_usable"], flush=True)
            else:
                rec["blanks"].append(pk)
                blank_curves.setdefault(se, []).append(np.asarray(snr, np.float32))
            if b and b % 50 == 0:
                print(se, "blank", b, flush=True)
        out["seasons"][se] = rec
        json.dump(out, open(os.path.join(WORK, f"r3_scan_{lov}_{RULE}.partial.json"), "w"), indent=1)
    np.savez(os.path.join(WORK, f"curves_{lov}_{RULE}.npz"), **{f"{k}_{q}": v[q] for k, v in curves.items() for q in v})
    if blank_curves:
        np.savez(os.path.join(WORK, f"blankcurves_{lov}_{RULE}.npz"), **{k: np.array(v) for k, v in blank_curves.items()})
    json.dump(out, open(os.path.join(RES, f"r3_scan_{lov}_{RULE}.json"), "w"), indent=1)


if __name__ == "__main__":
    {"lov": cmd_lov, "find": cmd_find, "fetch": cmd_fetch, "lov_wrong": cmd_lov_wrong, "scan": cmd_scan}[sys.argv[1]]()
