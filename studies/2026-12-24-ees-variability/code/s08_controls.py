"""Empty tracks and end-to-end constant-source injections on the exposures of every target.

No flux of a real target is measured here. For each target: up to --nnull parallel tracks (constant sky offset) are chosen,
measured empty, and measured again with injected constant sources. An injected source follows a track drawn from the
position uncertainty of the real target; it is centroided in the exposures where the real target has reported positions,
a new motion fit is made from those centroids, and forced photometry follows at the refitted track.

usage: python s08_controls.py --work W --set dev|hold|all --mags 25.0,26.0 --tag NAME [--shard i/n]
Output: WORK/controls/<tag>/<target>.pkl
"""
import argparse
import os
import pickle
import time
import zlib
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

from ees_geom import D2R, Track, mjd
from ees_psf import eval_points, psf_at
from ees_scene import DEF, local_sky, measure, predict_pixels, visits_of
from ees_tracks import Context, as_function, null_offsets
from s02_coverage import FLOOR

SEED = 20261224
KEEP = ("keys visit mid status flux var cov info chi stat estat sky skyrms flags nmask ntemp near maxres x y quad scale fbar").split()


def split_of(name):
    """Development (30 %) or holdout (70 %) half of the control sky, fixed by a hash of the target label."""
    return "dev" if zlib.crc32(f"{SEED}:{name}".encode()) % 10 < 3 else "hold"


def slim(m):
    return {k: m[k] for k in KEEP if k in m}


def centroid(td, i, pp, img, half=3.2):
    """One-step linearised position fit around the true position. Returns pixel offsets (dx, dy) and 2x2 covariance."""
    e = td.exps[i]
    x, y, tx, ty, ed = pp[i][:5]
    if ed < 4:
        return None
    m, r, ng = local_sky(e, x, y)
    if not np.isfinite(m):
        return None
    ix, iy = int(round(x)), int(round(y))
    yy, xx = np.mgrid[max(0, iy - 4):min(e.ny, iy + 5), max(0, ix - 4):min(2048, ix + 5)]
    yy, xx = yy.ravel(), xx.ravel()
    q = (np.hypot(xx - x, yy - y) < half)
    yy, xx = yy[q], xx[q]
    d = e.sci[yy, xx].astype(float) - m
    if i in img:
        sl, im = img[i]
        d += im[yy - sl[0].start, xx - sl[1].start]
    g = ~e.bad[yy, xx]
    fx, fy = xx.astype(float), yy.astype(float)
    p0 = eval_points(e.psf, fx, fy, x, y, tx, ty, 5)
    if (p0[g]**2).sum() < 0.6 * (p0**2).sum():
        return None
    h = 0.1
    gx = (eval_points(e.psf, fx, fy, x + h, y, tx, ty, 5) - eval_points(e.psf, fx, fy, x - h, y, tx, ty, 5)) / (2 * h)
    gy = (eval_points(e.psf, fx, fy, x, y + h, tx, ty, 5) - eval_points(e.psf, fx, fy, x, y - h, tx, ty, 5)) / (2 * h)
    A = np.column_stack([p0, gx, gy])[g]
    C = np.linalg.inv(A.T @ A) * r**2
    s = C @ (A.T @ d[g]) / r**2
    if s[0] <= 0:
        return None
    dx, dy = s[1] / s[0], s[2] / s[0]
    if np.hypot(dx, dy) > 1.2:
        return None
    return dx, dy, C[1:, 1:] / s[0]**2


def inject_images(td, pp, flux, rng, nsub=5):
    img = {}
    for i, e in enumerate(td.exps):
        x, y, tx, ty, ed = pp[i][:5]
        if ed < -10:
            continue
        F = (flux(e) if callable(flux) else flux) / e.scale
        ix, iy = int(round(x)), int(round(y))
        x0, x1, y0, y1 = max(0, ix - 11), min(2048, ix + 12), max(0, iy - 11), min(e.ny, iy + 12)
        if x1 - x0 < 9 or y1 - y0 < 9:
            continue
        yy, xx = np.mgrid[y0:y1, x0:x1]
        m = np.maximum(eval_points(e.psf, xx.ravel().astype(float), yy.ravel().astype(float), x, y, tx, ty, nsub), 0).reshape(xx.shape) * F
        img[i] = (np.s_[y0:y1, x0:x1], rng.poisson(m * e.gain) / e.gain)
    return img


def refit(ctx, td, name, pp, img, true_f, trk):
    """Motion fit from centroids of the injected source in the exposures that carry reported positions of the real target."""
    t, ra, dec, cov = [], [], [], []
    ix = {(e.visit, str(e.dither)): i for i, e in enumerate(td.exps)}
    for r in ctx.pos[name]:
        c = []
        for d in r["dithers"]:
            i = ix.get((r["visit"], d))
            z = None if i is None else centroid(td, i, pp, img)
            if z is None:
                continue
            e = td.exps[i]
            a = td.sky2pix(e, np.array([pp[i][5], pp[i][5] + 1 / 3600 / np.cos(pp[i][6] * D2R), pp[i][5]]), np.array([pp[i][6], pp[i][6], pp[i][6] + 1 / 3600]))
            J = np.linalg.inv(np.array([[a[0][1] - a[0][0], a[0][2] - a[0][0]], [a[1][1] - a[1][0], a[1][2] - a[1][0]]]))
            o = J @ np.array(z[:2])
            c.append((e.mid, o, J @ z[2] @ J.T))
        if not c:
            continue
        W = [np.linalg.inv(q[2] + np.eye(2) * FLOOR**2) for q in c]
        CC = np.linalg.inv(sum(W))
        o = CC @ sum(w @ q[1] for w, q in zip(W, c))
        tm = float(np.mean([q[0] for q in c]))
        R, D, _ = true_f(tm)
        t.append(tm), ra.append(R + o[0] / 3600 / np.cos(D * D2R)), dec.append(D + o[1] / 3600), cov.append(CC)
    if len(t) < 2:
        return None
    return Track(ctx.obs, np.array(t), np.array(ra), np.array(dec), cov)


def draw_true(trk, rng):
    """A track drawn from the joint posterior of the motion fit (one draw for all exposures)."""
    import copy
    q = copy.copy(trk)
    q.par = rng.multivariate_normal(trk.par, trk.cov)
    return q


CTX = None


def init(work, cov):
    global CTX
    CTX = Context(work, cov)


def run(args):
    name, a = args
    out = a["out"] / f"{name}.pkl"
    if out.exists():
        return name, 0, 0.0
    t0 = time.time()
    rng = np.random.default_rng([SEED, zlib.crc32(name.encode()), a["salt"]])
    td = CTX.data(name)
    trk = CTX.track(name)
    oth = OTHERS[OTHERS[:, 2] != hash_id(name)][:, :2]
    r0, d0 = trk.ra0, trk.dec0
    oth = oth[(np.abs(oth[:, 0] - r0) < 0.05) & (np.abs(oth[:, 1] - d0) < 0.05)]
    offs = null_offsets(td, trk, oth, rng, n=a["nnull"])
    res = []
    fluxes = [(mag, 10**(-0.4 * (mag - 23.9))) for mag in a["mags"]]
    if a["matched"]:                                    # constant source at the measured mean flux of the real target
        import ees_stats as es
        v = es.visits(pickle.load(open(CTX.work / "targets" / f"{name}.pkl", "rb"))["main"], a["gate"])
        mu = es.constant_fit(v)[1] if len(v["f"]) >= 2 else np.nan
        fluxes = [("matched", mu)] if np.isfinite(mu) and mu > 0 else []
    for j, (cf, ox, oy) in enumerate(offs):
        f0 = as_function(trk, (ox, oy))
        m0 = measure(td, f0, a["cfg"])
        rec = dict(target=name, off=(ox, oy), cover=cf, empty=slim(m0), inj=[])
        for mag, F in fluxes:
            tt = draw_true(trk, rng)
            ft = as_function(tt, (ox, oy))
            pp = predict_pixels(td, ft, DEF)
            img = inject_images(td, pp, F, rng)
            fit = refit(CTX, td, name, pp, img, ft, trk)
            m = None if fit is None else slim(measure(td, as_function(fit), a["cfg"], img=img, prep=m0["prep"]))
            rec["inj"].append(dict(mag=mag, flux=F, m=m))
        res.append(rec)
    tmp = out.with_suffix(".part")
    pickle.dump(dict(name=name, split=split_of(name), recs=res, seconds=time.time() - t0), open(tmp, "wb"))
    os.replace(tmp, out)
    return name, len(res), time.time() - t0


def hash_id(n):
    return float(int(n.split("-")[1]))


OTHERS = None


def main():
    global OTHERS
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--cov", type=Path, default=Path(__file__).resolve().parents[1] / "results/coverage_geom.csv")
    ap.add_argument("--set", default="dev")
    ap.add_argument("--names", nargs="*")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--mags", default="")
    ap.add_argument("--nnull", type=int, default=12)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--salt", type=int, default=0)
    ap.add_argument("--matched", action="store_true")
    ap.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "config/config.yaml")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    from ees_geom import rows
    OTHERS = np.array([[float(r["ra_deg"]), float(r["dec_deg"]), hash_id(r["target"])] for r in rows("positions.csv")])
    names = a.names or [r["target"] for r in rows("targets.csv") if a.set == "all" or split_of(r["target"]) == a.set]
    names = sorted(names, key=lambda n: zlib.crc32(f"order{n}".encode()))[:a.limit]
    out = a.work / "controls" / a.tag
    out.mkdir(parents=True, exist_ok=True)
    import yaml
    conf = yaml.safe_load(open(a.config))
    job = dict(matched=a.matched, gate=conf.get("gate"), out=out, mags=[float(v) for v in a.mags.split(",") if v], nnull=a.nnull, cfg=conf["engine"], salt=a.salt)
    t0 = time.time()
    with Pool(a.procs, initializer=init, initargs=(a.work, a.cov)) as pool:
        for i, (n, k, s) in enumerate(pool.imap_unordered(run, [(n, job) for n in names]), 1):
            if i % 10 == 0 or i == len(names):
                print(i, "/", len(names), n, k, f"{s:.1f} s, wall {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
