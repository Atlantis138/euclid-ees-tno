"""Assets for the phase-0 web page (euclid-ees/index.html).

  img/trk_<n>_<k>.png   9" cutouts of every track at each of its epochs, all centred on the same sky
                        point (the track's mean position) with one common stretch, so they blink
  img/field_<obs>.png   the whole VIS stack binned 32x32 (read row-block by row-block over HTTP,
                        never stored whole), with the pixel scale needed to place markers
  data/page.json        footprints of all 149 EES observations, the tracks with per-epoch positions,
                        and the numbers the page plots (from phase0.json and the S7-S9 outputs)
"""
import concurrent.futures as cf
import json
import os
import sys

import numpy as np
from PIL import Image
from scipy.spatial import ConvexHull
from astropy.io import fits
from astropy.wcs import WCS

from common import DATA, WORK, get, load, log, s3_url, save, stack_cutout

ROOT = os.path.dirname(DATA)
IMG = os.path.join(ROOT, "img")
os.makedirs(IMG, exist_ok=True)
HALF = 45          # px -> 9.1" stamps
FIELD_OBS = "66338"
BIN = 32


def to_png(a, lo, hi, path, scale=1):
    x = np.clip((a - lo) / (hi - lo), 0, 1)
    x = np.arcsinh(6 * x) / np.arcsinh(6)
    im = Image.fromarray((255 * (1 - x)).astype(np.uint8))     # dark sources on light ground
    if scale != 1:
        im = im.resize((im.width * scale, im.height * scale), Image.NEAREST)
    im.save(path, optimize=True)


def footprints(inv, used):
    out = []
    for o in inv:
        pts = np.array([p for f in o["vis"] for p in f["poly"]])
        if len(pts) < 3:
            continue
        h = ConvexHull(pts)
        poly = [[round(float(a), 4), round(float(b), 4)] for a, b in pts[h.vertices]]
        out.append(dict(id=o["id"], mjd=round(o["tmid_mjd"], 4), used=o["id"] in used, poly=poly))
    return out


def track_assets(p0, mot):
    trs = []
    for t, row in zip(mot["tier1"] + mot["tier2"], p0["motion"]["tracks"]):
        ep = []
        for d in t["dets"]:
            c = np.load(os.path.join(WORK, "cat", d["obs"] + ".npz"))
            ep.append(dict(obs=d["obs"], jd=float(c["epoch_jd"][0]), ra=float(c["ra_c"][d["i"]]),
                           dec=float(c["dec_c"][d["i"]]), mag=round(float(c["mag"][d["i"]]), 2)))
        ep.sort(key=lambda e: e["jd"])
        ra_m = np.mean([e["ra"] for e in ep])
        de_m = np.mean([e["dec"] for e in ep])
        cuts = []
        for e in ep:
            r = stack_cutout(e["obs"], ra_m, de_m, half=HALF)
            if r is None or r[0].shape != (2 * HALF + 1, 2 * HALF + 1):
                cuts.append(None)
                continue
            img, x0, y0, hdr, xf, yf = r
            w = WCS(fits.Header.fromstring(hdr))
            px, py = w.all_world2pix(e["ra"], e["dec"], 0)
            e["px"] = round(float(px) - x0, 2)
            e["py"] = round(float(py) - y0, 2)
            cuts.append(img)
        good = [c for c in cuts if c is not None]
        allv = np.concatenate([c.ravel() for c in good])
        med = np.median(allv)
        sig = 1.4826 * np.median(np.abs(allv - med))
        lo, hi = med - 2 * sig, med + 25 * sig
        for k, c in enumerate(cuts):
            if c is not None:
                to_png(c[::-1], lo, hi, os.path.join(IMG, f"trk_{row['n']}_{k}.png"))   # north up
                ep[k]["img"] = f"img/trk_{row['n']}_{k}.png"
        row = dict(row)
        row["epochs"] = ep
        row["stamp_px"] = 2 * HALF + 1
        trs.append(row)
        log("track", row["n"], row["ident"], len(good), "stamps")
    return trs


def field_preview(obs):
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    name = inv[obs]["stk"][0][0]
    url = s3_url(obs, name)
    meta = json.load(open(os.path.join(WORK, f"hdr_{obs}_stk.txt")))
    h = fits.Header.fromstring(meta["hdr"])
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    nby, nbx = ny // BIN, nx // BIN
    out = np.full((nby, nbx), np.nan, "f4")

    def block(j0):
        j1 = min(nby, j0 + 16)
        a = meta["data_start"] + j0 * BIN * nx * 4
        b = meta["data_start"] + j1 * BIN * nx * 4 - 1
        raw = np.frombuffer(get(url, headers={"Range": f"bytes={a}-{b}"}), ">f4").reshape((j1 - j0) * BIN, nx)
        v = raw[:, :nbx * BIN].reshape(j1 - j0, BIN, nbx, BIN).astype("f4")
        v = np.where(v == 0, np.nan, v)
        with np.errstate(all="ignore"):
            return j0, j1, np.nanmean(v, axis=(1, 3))

    with cf.ThreadPoolExecutor(8) as ex:
        for j0, j1, m in ex.map(block, range(0, nby, 16)):
            out[j0:j1] = m
    ok = np.isfinite(out)
    med = np.nanmedian(out)
    sig = 1.4826 * np.nanmedian(np.abs(out[ok] - med))
    shown = np.where(ok, out, med - 3 * sig)
    x = np.clip((shown - (med - 2 * sig)) / (40 * sig), 0, 1)
    x = np.arcsinh(10 * x) / np.arcsinh(10)
    g = (255 * (1 - x)).astype(np.uint8)
    g[~ok] = 255
    Image.fromarray(g[::-1]).save(os.path.join(IMG, f"field_{obs}.png"), optimize=True)
    log("field preview", obs, g.shape)
    return dict(obs=obs, nx=nx, ny=ny, bin=BIN, w=int(nbx), h=int(nby), hdr=meta["hdr"])


def compass(obs):
    """Display-frame unit vectors (x right, y down, after the row flip) for north and east."""
    h = fits.Header.fromstring(json.load(open(os.path.join(WORK, f"hdr_{obs}_stk.txt")))["hdr"])
    w = WCS(h)
    ra, de = w.wcs.crval
    x0, y0 = w.all_world2pix(ra, de, 0)
    out = {}
    for k, (dr, dd) in dict(N=(0, 0.001), E=(0.001 / np.cos(np.radians(de)), 0)).items():
        x1, y1 = w.all_world2pix(ra + dr, de + dd, 0)
        v = np.array([float(x1 - x0), -float(y1 - y0)])
        out[k] = [round(float(a), 3) for a in v / np.hypot(*v)]
    return out


def main():
    inv = load("inventory.json")["obs"]
    p0 = load("phase0.json")
    mot = load("motion.json")
    sub = load("subset.json")
    used = set(sub["obs"])
    out = dict(footprints=footprints(inv, used))
    out["tracks"] = track_assets(p0, mot) if "--no-stamps" not in sys.argv else []
    if "--no-field" not in sys.argv:
        fp = field_preview(FIELD_OBS)
        w = WCS(fits.Header.fromstring(fp.pop("hdr")))
        marks = []
        for t in out["tracks"]:
            e = [e for e in t["epochs"] if e["obs"] == FIELD_OBS]
            if e:
                x, y = w.all_world2pix(e[0]["ra"], e[0]["dec"], 0)
                marks.append(dict(n=t["n"], ident=t["ident"], fx=round(float(x) / BIN, 1),
                                  fy=round(fp["h"] - float(y) / BIN, 1)))
        fp["marks"] = marks
        out["field"] = fp
    # numbers for the charts
    inj = load("inject_66306.json")
    out["completeness"] = [dict(mag=c["mag"], frac=c["frac"], pos=c.get("pos_sigma_mas")) for c in inj["completeness"]]
    out["m50"] = inj["m50"]
    out["summary"] = {k: p0[k] for k in ("subset", "timing_offset_s", "astrometry", "depth", "known")}
    m = dict(p0["motion"])
    m.pop("tracks")
    out["motion"] = m
    rec = load("recover.json")["objects"]
    out["recover"] = [dict(name=r["name"], V=r["V"], unc3=r["unc3"], n_obs=r["n_obs"], n_found=r["n_found"],
                           offset=r.get("offset_arcsec"),
                           reasons=sorted({s.get("reason") for s in r["stacks"].values() if not s.get("found")} - {None}))
                      for r in rec]
    fk = load("motion_fake.json")["fakes"]
    out["fakes"] = [dict(m=round(f["mag"], 2), r=round(f["rate"], 4), d=round(f["dist_au"], 1),
                         ok=f["found_tier"] is not None,
                         fd=(f.get("fit_dist") or {}).get("au"), ks=(f.get("fit_dist") or {}).get("k_sig"))
                    for f in fk if len(f["dets"]) >= 3]
    out["compass"] = {o: compass(o) for o in sorted(used) if os.path.exists(os.path.join(WORK, f"hdr_{o}_stk.txt"))}
    save(os.path.join(ROOT, "data", "page.json"), out)
    log("page.json written")


if __name__ == "__main__":
    main()
