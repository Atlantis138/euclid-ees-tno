"""EXPLORATORY. P1-417 ratio that does not rely on the extrapolated position.

In 66308 the source is searched for within 0.30 arcsec of the prediction (highest matched-filter signal, four exposures combined), then the
scene-marginalised photometry is made at that peak. A search can only raise the late flux, so it is conservative against a fade. Injections
(true ratio 0-1, extrapolation error INF times the quoted one) go through the same search, and give the ratio interval by direct comparison
of the measured ratio with the injected distribution (Neyman, 2.5 % in each tail). Output: results/p1417/peak_search.json
"""
import argparse
import json
import os
import pickle
import zlib
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import yaml

import ees_stats as es
import s11_case as s11
from ees_geom import D2R
from ees_psf import eval_points
from ees_scene import DEF, local_sky, measure, predict_pixels
from ees_tracks import as_function
from s08_controls import SEED, draw_true, inject_images, refit, slim
from s32_recentre import jac
from s35_case_poserror import GRID, LATE

root = Path(__file__).resolve().parents[1]
RAD, STEP = 0.30, 0.06
OFF = np.array([(x, y) for x in np.arange(-RAD, RAD + 1e-9, STEP) for y in np.arange(-RAD, RAD + 1e-9, STEP) if np.hypot(x, y) <= RAD + 1e-9])


def peak(td, idx, P, img):
    """Coarse search inside the circle, then one refinement around the best point."""
    o, _ = search(td, idx, P, img, OFF)
    return search(td, idx, P, img, o + np.array([(x, y) for x in (-0.03, 0, 0.03) for y in (-0.03, 0, 0.03)]))


def search(td, idx, P, img, OFF):
    num, den = np.zeros(len(OFF)), np.zeros(len(OFF))
    for i in idx:
        e = td.exps[i]
        x0, y0, tx, ty = P[i][:4]
        m, r, _ = local_sky(e, x0, y0)
        if not np.isfinite(m):
            continue
        J = jac(td, e, P[i][5], P[i][6])
        ix, iy = int(round(x0)), int(round(y0))
        yy, xx = np.mgrid[max(0, iy - 8):min(e.ny, iy + 9), max(0, ix - 8):min(2048, ix + 9)]
        q = ~e.bad[yy, xx]
        yy, xx = yy[q], xx[q]
        d = e.sci[yy, xx].astype(float) - m
        if img and i in img:
            sl, im = img[i]
            k = (yy >= sl[0].start) & (yy < sl[0].stop) & (xx >= sl[1].start) & (xx < sl[1].stop)
            d[k] += im[yy[k] - sl[0].start, xx[k] - sl[1].start]
        for j, o in enumerate(OFF):
            x, y = np.array([x0, y0]) + J @ o
            s = np.hypot(xx - x, yy - y) < 3.2
            p = eval_points(e.psf, xx[s].astype(float), yy[s].astype(float), x, y, tx, ty, 5) / e.scale
            num[j] += (p @ d[s]) / r**2
            den[j] += (p @ p) / r**2
    sn = num / np.sqrt(np.maximum(den, 1e-30))
    j = int(np.argmax(sn))
    return OFF[j], float(sn[j])


def ratio_at_peak(td, f, m, cfg, gate, late, ref, img=None):
    v = es.visits(m, gate)
    if ref not in v["visit"] or late not in v["visit"]:
        return None
    idx = [i for i, e in enumerate(td.exps) if e.visit == late and m["status"][i] == "ok"]
    o, sn = peak(td, idx, predict_pixels(td, f, DEF), img)
    lt = np.array([td.exps[i].mid for i in idx])

    def g(t):
        ra, dec, w = f(t)
        if np.abs(lt - t).min() < 0.004:
            ra, dec = ra + o[0] / 3600 / np.cos(dec * D2R), dec + o[1] / 3600
        return ra, dec, w
    w = es.visits(measure(td, g, cfg, img=img), gate)
    if ref not in w["visit"] or late not in w["visit"]:
        return None
    a, b = w["visit"].index(ref), w["visit"].index(late)
    return w["f"][b] / w["f"][a], float(w["f"][b]), float(w["C"][b, b]**0.5), sn, float(np.hypot(*o))


def track(a):
    off, F, K, inf, gate, ref, late, grid = a
    G = s11.G
    ctx, td, trk = G["ctx"], G["td"], G["trk"]
    rng = np.random.default_rng([SEED, zlib.crc32(G["name"].encode()), 3600 + int(100 * inf), int(abs(off[1] * 1000)), int(abs(off[2] * 1000))])
    late_t = np.array([e.mid for e in td.exps if e.visit in LATE])
    s = np.sqrt(inf**2 - 1)
    prep = measure(td, as_function(trk, off[1:]), G["cfg"])["prep"]
    rec = []
    for r in grid:
        for _ in range(K):
            tt, dd = draw_true(trk, rng), draw_true(trk, rng)
            f0 = as_function(tt, off[1:])

            def ft(t):
                ra, dec, v = f0(t)
                if np.abs(late_t - t).min() < 0.004:
                    p, q = dd.predict(t)[:2], trk.predict(t)[:2]
                    ra, dec = ra + s * (p[0] - q[0]), dec + s * (p[1] - q[1])
                return ra, dec, v
            img = inject_images(td, predict_pixels(td, ft, DEF), lambda e: F * (r if e.visit in LATE else 1.0), rng)
            fit = refit(ctx, td, G["name"], predict_pixels(td, f0, DEF), img, f0, trk)
            if fit is None:
                continue
            fn = as_function(fit)
            z = ratio_at_peak(td, fn, measure(td, fn, G["cfg"], img=img, prep=prep), G["cfg"], gate, late, ref, img)
            if z is not None:
                rec.append((r, *z))
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--draws", type=int, default=8)
    ap.add_argument("--inflate", type=float, nargs="*", default=[1.54])
    ap.add_argument("--grid", type=float, nargs="*", default=[0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0])
    ap.add_argument("--ntrack", type=int)
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    D = pickle.load(open(a.work / "case_P1-417.pkl", "rb"))
    R = D["R"]
    F = R["injections"]["const_early"]["flux"]
    s11.init(a.work, root / "results/coverage_geom.csv", "P1-417", conf["engine"])
    obs = ratio_at_peak(s11.G["td"], as_function(s11.G["trk"]), D["main"], conf["engine"], conf["gate"], R["late"], R["ref"])
    out = dict(search_radius_arcsec=RAD, observed=dict(zip(("ratio", "late_flux", "late_sigma", "peak_snr", "offset_arcsec"), obs)))
    print(out, flush=True)
    with Pool(4, initializer=s11.init, initargs=(a.work, root / "results/coverage_geom.csv", "P1-417", conf["engine"])) as pool:
        for inf in a.inflate:
            z = [q for rec in pool.map(track, [(o, F, a.draws, inf, conf["gate"], R["ref"], R["late"], a.grid) for o in D["offs"][:a.ntrack]], chunksize=1) for q in rec]
            T = []
            for r in a.grid:
                x = np.array([q[1] for q in z if q[0] == r])
                T.append(dict(true=r, n=len(x), mean=float(x.mean()), sd=float(x.std()), frac_le_obs=float((x <= obs[0]).mean()), frac_ge_obs=float((x >= obs[0]).mean())))
            g = np.array([t["true"] for t in T])
            # smooth tails: normal model per ratio, interpolated between grid points
            t = np.array([(obs[0] - q["mean"]) / q["sd"] for q in T])
            xs = np.linspace(0, g.max(), 10001)
            ti = np.interp(xs, g, t)
            ok = np.abs(ti) < 1.96
            out[f"position_error_x{inf}"] = dict(table=T, best=float(xs[np.abs(ti).argmin()]), ci95=[float(xs[ok].min()), float(xs[ok].max())])
            print(inf, out[f"position_error_x{inf}"]["best"], out[f"position_error_x{inf}"]["ci95"], *[(q["true"], q["n"], round(q["mean"], 3), round(q["sd"], 3), q["frac_le_obs"], q["frac_ge_obs"]) for q in T], sep="\n", flush=True)
    json.dump(out, open(root / "results/p1417/peak_search.json", "w"), indent=1)


if __name__ == "__main__":
    main()
