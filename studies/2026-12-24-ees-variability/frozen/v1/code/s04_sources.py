"""Detect static field sources in every strip: windowed centroids, aperture fluxes, shapes, flags.

The strips of one target are reduced together. The neighbourhood of the target track is excluded
from the output (3 arcsec around the predicted position in every exposure) so no target flux is recorded here.
Output: WORK/sources/<target>.npz  (one row per source x exposure)
"""
import argparse
import csv
import os
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import sep

from ees_geom import QuadWCS
from s03_strips import load_strip
import json

FL_INVALID, FL_CRREG = 1, 512
RAD = (1.5, 2.5, 5.0, 10.0)
COLS = "exp_i quad x y ra dec xerr peak bkg rmsbkg f0 f1 f2 f3 e0 e1 e2 e3 nbad3 nbad10 flag a b fr50 sat".split()
_H = {}


def head(work, v, d):
    k = (v, d)
    if k not in _H:
        _H[k] = json.loads((work / "headers" / f"{v}_{d}.json").read_text())
    return _H[k]


def background(sci, bad, bw=64):
    b = sep.Background(sci, mask=bad, bw=bw, bh=bw, fw=3, fh=3)
    return b.back(), b.rms()


def one_strip(work, path, r, exp_i):
    m = load_strip(path)
    sci = m["sci"].astype("f4")
    bad = (m["flg"] & (FL_INVALID | (1 << 30))) != 0
    back, brms = background(sci, bad)
    im = np.ascontiguousarray(sci - back)
    err = np.ascontiguousarray(np.maximum(m["rms"], 0.1))
    try:
        ob = sep.extract(im, 2.0, err=err, mask=bad, minarea=4, deblend_nthresh=16, deblend_cont=0.005, clean=True)
    except Exception:                                                  # noqa: BLE001  pixel stack overflow near very bright stars
        return np.zeros((0, len(COLS)))
    x, y = ob["x"].astype(float), ob["y"].astype(float)
    g = (x > 14) & (x < 2033) & (y > 14) & (y < im.shape[0] - 15) & (ob["npix"] < 4000)
    ob, x, y = ob[g], x[g], y[g]
    if len(x) == 0:
        return np.zeros((0, len(COLS)))
    fl = [sep.sum_circle(im, x, y, r_, err=err, mask=bad, subpix=5) for r_ in RAD]
    keep = fl[1][0] / fl[1][1] > 7
    ob, x, y, fl = ob[keep], x[keep], y[keep], [tuple(a[keep] for a in f) for f in fl]
    fr, _ = sep.flux_radius(im, x, y, np.full(len(x), 10.0), 0.5, mask=bad, subpix=5)
    xw, yw, fw = sep.winpos(im, x, y, np.full(len(x), 0.75), mask=bad)
    ok = np.hypot(xw - x, yw - y) < 1.5
    xw, yw = np.where(ok, xw, x), np.where(ok, yw, y)
    ix, iy = np.round(xw).astype(int), np.round(yw).astype(int)
    cum = np.pad(bad.astype("i4").cumsum(0).cumsum(1), ((1, 0), (1, 0)))

    def nb(h):
        x0, x1 = np.clip(ix - h, 0, 2048), np.clip(ix + h + 1, 0, 2048)
        y0, y1 = np.clip(iy - h, 0, im.shape[0]), np.clip(iy + h + 1, 0, im.shape[0])
        return cum[y1, x1] - cum[y0, x1] - cum[y1, x0] + cum[y0, x0]
    w = QuadWCS(head(work, r["visit"], r["dither"])["quads"][m["quad"] - 1])
    ra, dec = w.pix2sky(xw, yw + m["y0"])
    sat = np.array([sci[max(0, j - 2):j + 3, max(0, i - 2):i + 3].max() for i, j in zip(ix, iy)]) if len(ix) else np.zeros(0)
    tx, ty = float(r["x0"]), float(r["y0"]) - m["y0"]
    far = np.hypot(xw - tx, yw - ty) > 30
    out = np.column_stack([np.full(len(xw), exp_i), np.full(len(xw), m["quad"]), xw, yw + m["y0"], ra, dec, 0.7 * fl[1][1] / fl[1][0],
                           ob["peak"], back[iy, ix], brms[iy, ix], *[f[0] for f in fl], *[f[1] for f in fl], nb(1), nb(8), ob["flag"], ob["a"], ob["b"], fr, sat])
    return out[far]


def run(args):
    work, name, rs = args
    p = work / "sources" / f"{name}.npz"
    if p.exists():
        return name, -1
    T, keys = [], []
    for i, r in enumerate(rs):
        q = work / "strips" / name / f"{name}_{r['visit']}_{r['dither']}.strip"
        keys.append(f"{r['visit']}_{r['dither']}")
        if q.exists():
            T.append(one_strip(work, q, r, i))
    a = np.concatenate(T) if T else np.zeros((0, len(COLS)))
    tmp = p.with_suffix(".part.npz")
    np.savez_compressed(tmp, tab=a.astype("f8"), cols=COLS, keys=keys)
    os.replace(tmp, p)
    return name, len(a)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--cov", type=Path, required=True)
    ap.add_argument("--roles", default="PILOT")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    (a.work / "sources").mkdir(exist_ok=True)
    g = defaultdict(list)
    for r in csv.DictReader(open(a.cov)):
        if r["role"] in a.roles.split(",") and r["quad"] != "0":
            g[r["target"]].append(r)
    with Pool(a.procs) as pool:
        for i, (n, k) in enumerate(pool.imap_unordered(run, [(a.work, n, rs) for n, rs in sorted(g.items())]), 1):
            if i % 25 == 0 or i == len(g):
                print(i, "/", len(g), n, k, flush=True)


if __name__ == "__main__":
    main()
