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


if __name__ == "__main__":
    {"lov": cmd_lov, "find": cmd_find, "fetch": cmd_fetch}[sys.argv[1]]()
