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


if __name__ == "__main__":
    dict(headers=cmd_headers, targets=cmd_targets)[sys.argv[1]]()
