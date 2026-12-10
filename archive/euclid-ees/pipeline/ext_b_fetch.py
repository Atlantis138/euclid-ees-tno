"""PLAN_EXT B1: fetch only the DECam CCDs that hold the targets (NOIRLab archive, per-HDU retrieval).

usage: python3 ext_b_fetch.py ccds     # CCD map from one full exposure -> work/decam/ccds.json
       python3 ext_b_fetch.py fetch    # ooi + ood for every needed exposure, only those CCDs
"""
import concurrent.futures as cf
import json
import os
import sys
import time
import urllib.request

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from common import WORK, log
from ext_common import Observers, fit_track, tracks

D = os.path.join(WORK, "decam")
URL = "https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus={hdus}"
CAND = [1, 2, 3, 9, 11, 12, 13, 15, 16, 17, 18, 19, 21, 22]
KNOWN = [0, 10, 14, 20]
T_DECAM = 2460309.5642     # middle of the r sequence (UTC JD)


def exposures():
    rows = json.load(open(os.path.join(D, "find.json")))[1:]
    ex = {}
    for r in rows:
        if abs(r["ra_center"] - 12.85) > 0.2 or abs(r["dec_center"] - 5.63) > 0.2 or r["exposure"] < 30:
            continue
        key = os.path.basename(r["archive_filename"]).split("_o")[0]
        e = ex.setdefault(key, dict(key=key, band=r["ifilter"][0], exptime=r["exposure"], caldat=r["caldat"],
                                    dateobs=r["dateobs_center"]))
        e[r["prod_type"]] = r["md5sum"]
    return sorted(ex.values(), key=lambda e: e["dateobs"])


def line_points():
    """Sky points that must be covered: each target's parallax line (Delta 10-200 AU) at the DECam time."""
    O = Observers()
    T = tracks()
    pts = {}
    for n in CAND + KNOWN:
        p = []
        for Dl in np.geomspace(10, 200, 30):
            b, par, cov, chi2, dof = fit_track(O, T[n], Dl)
            r, d = b.radec(par, "w84", T_DECAM)
            p.append((float(r[0]), float(d[0])))
        pts[n] = p
    return pts


def ccd_map():
    full = [f for f in os.listdir(D) if f.startswith("full_")][0]
    hl = fits.open(os.path.join(D, full))
    pts = line_points()
    need, per = set(), {}
    margin = 150 / 0.263   # px: fake lines are shifted up to 120"
    for h in hl[1:]:
        w = WCS(h.header)
        ny, nx = h.header["NAXIS2"], h.header["NAXIS1"]
        name = h.header["EXTNAME"]
        for n, p in pts.items():
            x, y = w.all_world2pix(np.array(p)[:, 0], np.array(p)[:, 1], 0)
            if np.any((x > -margin) & (x < nx + margin) & (y > -margin) & (y < ny + margin)):
                need.add(name)
                per.setdefault(n, []).append(name)
    idx = {h.header["EXTNAME"]: k for k, h in enumerate(hl) if k}
    json.dump(dict(ccds=sorted(need, key=lambda c: idx[c]), hdu=idx, per_target=per, line_points=pts),
              open(os.path.join(D, "ccds.json"), "w"), indent=1)
    log("CCDs needed:", len(need), sorted(need, key=lambda c: idx[c]))
    for n in per:
        log(n, per[n])


def fetch_one(md5, hdus, out):
    if os.path.exists(out):
        return out, 0
    t = time.time()
    for k in range(5):
        try:
            with urllib.request.urlopen(URL.format(md5=md5, hdus=hdus), timeout=1800) as r, open(out + ".part", "wb") as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            fits.open(out + ".part").info(output=False)
            os.replace(out + ".part", out)
            return out, time.time() - t
        except Exception as ex:
            log("retry", out, ex)
            time.sleep(10 * (k + 1))
    raise RuntimeError(out)


def fetch():
    m = json.load(open(os.path.join(D, "ccds.json")))
    hdus = ",".join(["0"] + [str(m["hdu"][c]) for c in m["ccds"]])
    jobs = []
    for e in exposures():
        if e["caldat"] == "2023-12-30" or (e["caldat"] == "2023-12-29" and e["band"] == "r"):
            for kind in ("image", "dqmask"):
                if kind in e:
                    jobs.append((e[kind], hdus, os.path.join(D, f"{e['key']}_{e['band']}_{kind}.fits")))
    # r first, then i, g, 12-30 r, then z
    order = {"r": 0, "i": 1, "g": 2, "z": 4}
    jobs.sort(key=lambda j: (order[os.path.basename(j[2]).split("_")[3]] + (2.5 if "231230" in j[2] else 0), j[2]))
    log(len(jobs), "files to fetch; HDUs", hdus)
    with cf.ThreadPoolExecutor(4) as ex:
        for out, dt in ex.map(lambda j: fetch_one(*j), jobs):
            log("got", os.path.basename(out), f"{os.path.getsize(out) / 1e6:.0f} MB {dt:.0f} s")


if __name__ == "__main__":
    dict(ccds=ccd_map, fetch=fetch)[sys.argv[1]]()
