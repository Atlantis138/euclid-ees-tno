"""Aggregate centroid offsets (measured minus predicted position) of real targets, in detector and sky axes.

Astrometric check made before the freeze: prints means over many objects only, no flux and no per-object value.
"""
import argparse
import os
import sys
import zlib
from multiprocessing import Pool

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

from ees_geom import D2R, rows
from ees_scene import predict_pixels
from ees_tracks import Context, as_function
from s08_controls import centroid


def init(w, c):
    global CTX
    CTX = Context(w, c)


def run(n):
    td, trk = CTX.data(n), CTX.track(n)
    f = as_function(trk)
    P = predict_pixels(td, f)
    o = []
    for i, e in enumerate(td.exps):
        z = centroid(td, i, P, {})
        if z is None:
            continue
        ra, dec = P[i][5:7]
        a = td.sky2pix(e, np.array([ra, ra + 1 / 3600 / np.cos(dec * D2R), ra]), np.array([dec, dec, dec + 1 / 3600]))
        J = np.linalg.inv(np.array([[a[0][1] - a[0][0], a[0][2] - a[0][0]], [a[1][1] - a[1][0], a[1][2] - a[1][0]]]))
        s = J @ np.array(z[:2])
        v = np.array(f(e.mid)[2])
        v = v / np.hypot(*v)
        o.append([z[0], z[1], z[2][0, 0], z[2][1, 1], s[0], s[1], s @ v, s @ np.array([-v[1], v[0]]), e.quad, e.mid])
    return np.array(o).reshape(-1, 10)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--n", type=int, default=60)
    a = ap.parse_args()
    from pathlib import Path
    names = sorted([r["target"] for r in rows("targets.csv") if r["role"] in ("PRIMARY", "PILOT")], key=lambda n: zlib.crc32(f"off{n}".encode()))[:a.n]
    with Pool(4, initializer=init, initargs=(a.work, Path(__file__).resolve().parents[1] / "results/coverage_geom.csv")) as p:
        A = np.concatenate(p.map(run, names, chunksize=2))
    ok = np.sqrt(A[:, 2:4].max(1)) < 0.35
    A = A[ok]
    w = 1 / (A[:, 2:4] + 0.1**2)
    for nm, c, k in (("det x px", 0, 0), ("det y px", 1, 1)):
        print(nm, "mean %.4f +- %.4f" % (np.average(A[:, c], weights=w[:, k]), w[:, k].sum()**-0.5), "pull hw68 %.2f" % (np.diff(np.percentile(A[:, c] / np.sqrt(A[:, k + 2]), [15.87, 84.13]))[0] / 2))
    ws = 1 / (0.01 * (A[:, 2] + A[:, 3]) / 2 + 0.01**2)
    for nm, c in (("RA", 4), ("Dec", 5), ("along", 6), ("cross", 7)):
        print(nm, "mean %.2f +- %.2f mas" % (1e3 * np.average(A[:, c], weights=ws), 1e3 * ws.sum()**-0.5))
    h = A[:, 8] % 144
    up = ((A[:, 8] - 1) // 24).astype(int)
    for s, q in (("CCD rows 1-3", up < 3), ("CCD rows 4-6", up >= 3)):
        print(s, q.sum(), "det x %.4f y %.4f" % tuple(np.average(A[q, c], weights=w[q, c]) for c in (0, 1)))
    print("n exposures", len(A))
