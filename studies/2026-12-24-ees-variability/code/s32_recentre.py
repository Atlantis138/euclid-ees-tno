"""EXPLORATORY (after the results were seen). Can position errors of the motion fit imitate brightness changes?

For every visit the common sky offset between the source and the predicted track is measured from the pixels (joint fit of one flux and one
offset to all accepted exposures of the visit), the track is moved by that offset and the full photometry is repeated. Exactly the same is done
to constant sources injected on empty parallel tracks (--ninj per object, flux = measured mean, position error from the object's own track
covariance, re-centroided and refitted). A visit is moved only when the offset is known to better than 0.030 arcsec per axis.
Output: WORK/recentre/<target>.pkl
"""
import argparse
import os
import pickle
import time
import zlib
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import yaml

import ees_stats as es
import s08_controls as s8
from ees_geom import D2R, rows
from ees_psf import eval_points
from ees_scene import DEF, local_sky, measure, predict_pixels
from ees_tracks import Context, as_function, null_offsets

root = Path(__file__).resolve().parents[1]
SMAX, OMAX = 0.030, 0.30


def jac(td, e, ra, dec):
    a = td.sky2pix(e, np.array([ra, ra + 1 / 3600 / np.cos(dec * D2R), ra]), np.array([dec, dec, dec + 1 / 3600]))
    return np.array([[a[0][1] - a[0][0], a[0][2] - a[0][0]], [a[1][1] - a[1][0], a[1][2] - a[1][0]]])        # pixel per arcsec


def visit_offset(td, idx, P, img, half=3.2):
    """Joint fit of one flux and one sky offset (arcsec, east and north) to the exposures of one visit."""
    o, C = np.zeros(2), None
    S = [local_sky(td.exps[i], *P[i][:2]) for i in idx]
    for it in range(5):
        N, b = np.zeros((3, 3)), np.zeros(3)
        for i, (m, r, _) in zip(idx, S):
            if not np.isfinite(m):
                continue
            e = td.exps[i]
            J = jac(td, e, P[i][5], P[i][6])
            x0, y0 = P[i][:2]
            x, y = np.array([x0, y0]) + J @ o
            ix, iy = int(round(x0)), int(round(y0))
            yy, xx = np.mgrid[max(0, iy - 7):min(e.ny, iy + 8), max(0, ix - 7):min(2048, ix + 8)]
            q = (np.hypot(xx - x, yy - y) < half) & ~e.bad[yy, xx]
            yy, xx = yy[q], xx[q]
            d = e.sci[yy, xx].astype(float) - m
            if img and i in img:
                sl, im = img[i]
                iny = (yy >= sl[0].start) & (yy < sl[0].stop) & (xx >= sl[1].start) & (xx < sl[1].stop)
                d[iny] += im[yy[iny] - sl[0].start, xx[iny] - sl[1].start]
            tx, ty = P[i][2:4]
            fx, fy, h = xx.astype(float), yy.astype(float), 0.1
            g = lambda u, v: eval_points(e.psf, fx, fy, u, v, tx, ty, 5)
            G = np.column_stack([(g(x + h, y) - g(x - h, y)) / (2 * h), (g(x, y + h) - g(x, y - h)) / (2 * h)]) @ J
            A = np.column_stack([g(x, y), G]) / e.scale
            v = r**2 + np.maximum(A[:, 0] * 0.1, 0) / max(e.gain, 1e-3)
            N += (A / v[:, None]).T @ A
            b += (A / v[:, None]).T @ d
        try:
            C = np.linalg.inv(N)
        except np.linalg.LinAlgError:
            return None
        s = C @ b
        if s[0] <= 0:
            return None
        step = s[1:] / s[0]
        n = np.hypot(*step)
        o = o + step * min(1, 0.05 / max(n, 1e-9))
        if np.hypot(*o) > OMAX:
            return None
        if n < 5e-4:
            break
    return o, C[1:, 1:] / s[0]**2, s[0]


def recentre(td, f, m, cfg, gate, img=None):
    """Photometry on the track moved to the measured position in each visit."""
    P = predict_pixels(td, f, DEF)
    ok = es.gate(m, gate)
    vis = np.array(m["visit"])
    off, rec = {}, {}
    for v in dict.fromkeys(vis[ok]):
        z = visit_offset(td, np.where(ok & (vis == v))[0], P, img)
        if z is None:
            continue
        s = float(np.sqrt(np.diag(z[1]).max()))
        rec[v] = (z[0], z[1], z[2], s)
        if s < SMAX:
            off[v] = z[0]
    tm = np.array([e.mid for e in td.exps])
    ev = [e.visit for e in td.exps]

    def g(t):
        ra, dec, w = f(t)
        o = off.get(ev[int(np.argmin(np.abs(tm - t)))], (0.0, 0.0))
        return ra + o[0] / 3600 / np.cos(dec * D2R), dec + o[1] / 3600, w
    return s8.slim(measure(td, g, cfg, img=img)), rec


def init(work, cov):
    global CTX
    CTX = Context(work, cov)
    s8.CTX = CTX


def run(args):
    name, a = args
    out = a["out"] / f"{name}.pkl"
    if out.exists():
        return name, 0.0
    t0 = time.time()
    rng = np.random.default_rng([s8.SEED, zlib.crc32(name.encode()), 909])
    td, trk = CTX.data(name), CTX.track(name)
    m = pickle.load(open(CTX.work / "targets" / f"{name}.pkl", "rb"))["main"]
    f = as_function(trk)
    R = dict(name=name, inj=[])
    R["real"], R["off"] = recentre(td, f, m, a["cfg"], a["gate"])
    R["track_cov"] = {e.visit: trk.predict(e.mid)[2] for e in td.exps}
    R["reported"] = [r["visit"] for r in CTX.pos[name]]
    v = es.visits(m, a["gate"])
    mu = es.constant_fit(v)[1] if len(v["f"]) >= 2 else np.nan
    if np.isfinite(mu) and mu > 0:
        oth = OTHERS[OTHERS[:, 2] != s8.hash_id(name)][:, :2]
        oth = oth[(np.abs(oth[:, 0] - trk.ra0) < 0.05) & (np.abs(oth[:, 1] - trk.dec0) < 0.05)]
        for cf, ox, oy in null_offsets(td, trk, oth, rng, n=a["ninj"]):
            ft = as_function(s8.draw_true(trk, rng), (ox, oy))
            pp = predict_pixels(td, ft, DEF)
            img = s8.inject_images(td, pp, mu, rng)
            fit = s8.refit(CTX, td, name, pp, img, ft, trk)
            if fit is None:
                continue
            fn = as_function(fit)
            m1 = measure(td, fn, a["cfg"], img=img)
            m2, rec = recentre(td, fn, m1, a["cfg"], a["gate"], img)
            R["inj"].append(dict(flux=mu, m=s8.slim(m1), m2=m2, off=rec))
    R["seconds"] = time.time() - t0
    tmp = out.with_suffix(".part")
    pickle.dump(R, open(tmp, "wb"))
    os.replace(tmp, out)
    return name, time.time() - t0


OTHERS = None


def main():
    global OTHERS
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--ninj", type=int, default=3)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--names", nargs="*")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    OTHERS = np.array([[float(r["ra_deg"]), float(r["dec_deg"]), s8.hash_id(r["target"])] for r in rows("positions.csv")])
    names = a.names or [r["target"] for r in rows("targets.csv")]
    names = sorted(names, key=lambda n: zlib.crc32(f"order{n}".encode()))[:a.limit]
    out = a.work / "recentre"
    out.mkdir(exist_ok=True)
    job = dict(out=out, cfg=conf["engine"], gate=conf["gate"], ninj=a.ninj)
    t0 = time.time()
    with Pool(a.procs, initializer=init, initargs=(a.work, root / "results/coverage_geom.csv")) as pool:
        for i, (n, s) in enumerate(pool.imap_unordered(run, [(n, job) for n in names]), 1):
            if i % 20 == 0 or i == len(names):
                print(i, "/", len(names), f"wall {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
