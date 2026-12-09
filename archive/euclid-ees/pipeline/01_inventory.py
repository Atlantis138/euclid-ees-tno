"""S1: inventory of every EES frame, the files behind each observation, and
which observations overlap on the sky (and how far apart in time).

Output: data/inventory.json, work/coverage.npz (per-observation sky masks on
a 30" grid in a tangent plane centred on the EES area).
"""
import re
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from matplotlib.path import Path

from common import tap, s3_list, save, log, WORK, MJD0, MJD1, BOX

RA_C, DEC_C = 9.8, 4.2           # tangent point of the bookkeeping grid
CELL = 30.0 / 3600               # grid step, degrees
COLS = ("observation_id, file_name, instrument_name, filter_name, observation_date_time_utc, "
        "start_time_mjd, duration, ra, dec, pa, frame_seq, stc_s")


def tan(ra, dec):
    """Gnomonic projection about (RA_C, DEC_C), degrees."""
    a, d = np.radians(ra), np.radians(dec)
    a0, d0 = np.radians(RA_C), np.radians(DEC_C)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    x = np.cos(d) * np.sin(a - a0) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
    return np.degrees(x), np.degrees(y)


def polygon(stc):
    v = [float(t) for t in re.findall(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", stc)]
    return np.array(v).reshape(-1, 2)


def main():
    where = (f"ra BETWEEN {BOX['ra0']} AND {BOX['ra1']} AND dec BETWEEN {BOX['dec0']} AND {BOX['dec1']} "
             f"AND start_time_mjd BETWEEN {MJD0} AND {MJD1}")
    rows = tap(f"SELECT {COLS} FROM dr1.calibrated_frame WHERE {where} ORDER BY start_time_mjd")
    log("frames:", len(rows))

    obs = {}
    for r in rows:
        o = obs.setdefault(r["observation_id"], dict(id=r["observation_id"], vis=[], nisp=[]))
        f = dict(file=r["file_name"], t=r["observation_date_time_utc"], mjd=float(r["start_time_mjd"]),
                 exp=float(r["duration"]), ra=float(r["ra"]), dec=float(r["dec"]), pa=float(r["pa"]),
                 seq=r["frame_seq"], poly=polygon(r["stc_s"]).round(6).tolist())
        if r["instrument_name"] == "VIS":
            o["vis"].append(f)
        else:
            f["band"] = r["filter_name"].replace("NIR_", "")
            o["nisp"].append(f)
    ids = sorted(obs, key=lambda k: min(f["mjd"] for f in obs[k]["vis"] + obs[k]["nisp"]))
    log("observations:", len(ids), " with VIS:", sum(bool(obs[k]["vis"]) for k in ids))

    def files(oid):
        out = {}
        for pre in ("VIS", "VIS_QUAD", "NIR"):
            out[pre] = [(k.split("/")[-1], s) for k, s in s3_list(f"dr1/{pre}/{oid}/")]
        return oid, out

    with ThreadPoolExecutor(8) as ex:
        for oid, fl in ex.map(files, ids):
            o = obs[oid]
            vis = fl["VIS"]
            o["stk"] = [(n, s) for n, s in vis if "SWL-STK" in n]
            o["wgt"] = [(n, s) for n, s in vis if "SWL-WGT" in n]
            o["psf"] = [(n, s) for n, s in vis if "SWL-PSF" in n]
            o["det"] = [(n, s) for n, s in fl["VIS_QUAD"] if "SWL-DET" in n]
            o["nir_img"] = [(n, s) for n, s in fl["NIR"] if "CAL-IMAGE_" in n]
            o["bytes"] = dict(VIS=sum(s for _, s in vis), VIS_QUAD=sum(s for _, s in fl["VIS_QUAD"]),
                              NIR=sum(s for _, s in fl["NIR"]))
    log("S3 listed")

    # sky masks on a common grid: union of all VIS frame polygons of an observation
    allp = np.vstack([np.array(f["poly"]) for k in ids for f in obs[k]["vis"]])
    X, Y = tan(allp[:, 0], allp[:, 1])
    x0, x1, y0, y1 = X.min() - 0.05, X.max() + 0.05, Y.min() - 0.05, Y.max() + 0.05
    gx = np.arange(x0, x1, CELL)
    gy = np.arange(y0, y1, CELL)
    GX, GY = np.meshgrid(gx, gy)
    pts = np.column_stack([GX.ravel(), GY.ravel()])
    masks = np.zeros((len(ids), pts.shape[0]), bool)
    for i, k in enumerate(ids):
        for f in obs[k]["vis"]:
            p = np.array(f["poly"])
            px, py = tan(p[:, 0], p[:, 1])
            masks[i] |= Path(np.column_stack([px, py])).contains_points(pts)
    cell_deg2 = CELL ** 2
    np.savez_compressed(f"{WORK}/coverage.npz", masks=masks, gx=gx, gy=gy, ids=np.array(ids))
    depth = masks.sum(0)
    log("area covered >=1: %.2f deg2, >=2: %.2f, >=3: %.2f, median depth in covered %.1f" % (
        (depth >= 1).sum() * cell_deg2, (depth >= 2).sum() * cell_deg2, (depth >= 3).sum() * cell_deg2,
        np.median(depth[depth > 0])))

    tmid = {k: np.mean([f["mjd"] + f["exp"] / 2 / 86400 for f in obs[k]["vis"]]) if obs[k]["vis"] else None
            for k in ids}
    pairs = []
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            n = int((masks[i] & masks[j]).sum())
            if n:
                pairs.append(dict(a=ids[i], b=ids[j], deg2=round(n * cell_deg2, 4),
                                  dt_h=round(abs(tmid[ids[j]] - tmid[ids[i]]) * 24, 3)))
    log("overlapping pairs:", len(pairs))

    out = []
    for i, k in enumerate(ids):
        o = obs[k]
        o["tmid_mjd"] = tmid[k]
        o["area_deg2"] = round(masks[i].sum() * cell_deg2, 4)
        o["vis"].sort(key=lambda f: f["mjd"])
        o["nisp"].sort(key=lambda f: f["mjd"])
        out.append(o)
    save("inventory.json", dict(
        note="EES frames from ESA dr1.calibrated_frame; files from s3://nasa-irsa-euclid-dr1/dr1/{VIS,VIS_QUAD,NIR}/<obs>/",
        grid=dict(ra_c=RA_C, dec_c=DEC_C, cell_deg=CELL),
        n_obs=len(out), obs=out, pairs=pairs,
        depth_hist={int(d): int((depth == d).sum()) for d in np.unique(depth)}))
    tot = {p: sum(o["bytes"][p] for o in out) / 1e12 for p in ("VIS", "VIS_QUAD", "NIR")}
    log("TB:", {k: round(v, 2) for k, v in tot.items()},
        " obs with STK:", sum(bool(o["stk"]) for o in out), " with NISP images:", sum(bool(o["nir_img"]) for o in out))


if __name__ == "__main__":
    sys.exit(main())
