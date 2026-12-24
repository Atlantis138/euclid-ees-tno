"""EXPLORATORY. P1-417 with a larger position error in the visits without a reported position.

The recentring test (s33) found that offsets in unreported visits are about 1.5 times what the track covariance and the centroid noise give.
Here the injected sources get an extra displacement in 66306 and 66308, so that the total extrapolation error is INF times the quoted one,
and the ratio interval of s24 is calibrated again. Output: results/p1417/position_error.json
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
from s08_controls import SEED, draw_true, inject_images, refit, slim
from ees_scene import DEF, measure, predict_pixels
from ees_tracks import as_function

root = Path(__file__).resolve().parents[1]
GRID = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
LATE = {"66306", "66308"}


def track(a):
    off, F, K, inf = a
    G = s11.G
    ctx, td, trk = G["ctx"], G["td"], G["trk"]
    rng = np.random.default_rng([SEED, zlib.crc32(G["name"].encode()), 3500 + int(100 * inf), int(abs(off[1] * 1000)), int(abs(off[2] * 1000))])
    m0 = measure(td, as_function(trk, off[1:]), G["cfg"])
    late_t = np.array([e.mid for e in td.exps if e.visit in LATE])
    s = np.sqrt(inf**2 - 1)
    rec = []
    for r in GRID:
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
            rec.append((r, None if fit is None else slim(measure(td, as_function(fit), G["cfg"], img=img, prep=m0["prep"]))))
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--draws", type=int, default=8)
    ap.add_argument("--inflate", type=float, nargs="*", default=[1.0, 1.54, 2.0])
    a = ap.parse_args()
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    D = pickle.load(open(a.work / "case_P1-417.pkl", "rb"))
    R = D["R"]
    f = s11.contrast(D["visits"], R["ref"], R["late"])[0]
    obs, F = f[1] / f[0], R["injections"]["const_early"]["flux"]
    out = dict(observed=float(obs))
    with Pool(4, initializer=s11.init, initargs=(a.work, root / "results/coverage_geom.csv", "P1-417", conf["engine"])) as pool:
        for inf in a.inflate:
            z = {r: [] for r in GRID}
            for rec in pool.map(track, [(o, F, a.draws, inf) for o in D["offs"]], chunksize=1):
                for r, m in rec:
                    if m is None:
                        continue
                    c = s11.contrast(es.visits(m, conf["gate"]), R["ref"], R["late"])
                    if c is not None:
                        z[r].append(c[0][1] / c[0][0])
            T = np.array([(r, np.mean(z[r]), np.std(z[r]), np.mean(np.array(z[r]) <= obs), len(z[r])) for r in GRID])
            pm, ps = np.polyfit(T[:, 0], T[:, 1], 1), np.polyfit(T[:, 0], T[:, 2], 1)
            x = np.linspace(0, 1.5, 15001)
            t = (obs - np.polyval(pm, x)) / np.polyval(ps, x)
            ok = np.abs(t) < 1.96
            out[f"position_error_x{inf}"] = dict(best=float(x[np.abs(t).argmin()]), ci95=[float(x[ok].min()), float(x[ok].max())], mean_recovery_of_constant=float(T[-1, 1]), constant_le_observed=float(T[-1, 3]), n_constant=int(T[-1, 4]),
                                                 table=[dict(true=float(q[0]), mean=float(q[1]), sd=float(q[2]), frac_le_obs=float(q[3]), n=int(q[4])) for q in T])
            print(inf, {k: v for k, v in out[f"position_error_x{inf}"].items() if k != "table"}, flush=True)
    json.dump(out, open(root / "results/p1417/position_error.json", "w"), indent=1)


if __name__ == "__main__":
    main()
