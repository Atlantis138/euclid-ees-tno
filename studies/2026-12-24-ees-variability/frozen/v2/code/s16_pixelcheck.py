"""Pixel-level check of the flux-level detectability: variable sources injected in the images and taken through the whole pipeline.

Each injection (object, parallel track, light curve, phase) also gets its flux-level detection probability from the same light curve,
so that the summed probability and the number of pixel-level detections can be compared directly.
Outputs: WORK/pixelcheck/<target>.pkl, results/injections_variable.csv (one row per injection), results/pixelcheck_summary.json
"""
import argparse
import csv
import json
import os
import pickle
import zlib
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import yaml

import ees_stats as es
from ees_geom import rows
from ees_lc import relative_flux
from ees_scene import DEF, measure, predict_pixels
from ees_tracks import Context, as_function, null_offsets
from s08_controls import SEED, draw_true, inject_images, refit, slim
from s12_tests import FB, draw, mag, qstat

CURVES = [("const", 0.0, 8.0), ("sin", 0.4, 8.0), ("sin", 0.6, 8.0), ("sin", 1.0, 8.0), ("sin", 0.6, 4.0), ("sin", 1.0, 3.74), ("double", 0.6, 10.0), ("double", 1.0, 7.48), ("eclipse", 1.0, 8.0), ("eclipse", 1.75, 12.0), ("drop", 0.6, np.nan), ("drop", 1.75, np.nan)]
G = {}


def init(work, conf):
    G["ctx"] = Context(work, Path(__file__).resolve().parents[1] / "results/coverage_geom.csv")
    G["conf"], G["work"] = conf, work
    T = pickle.load(open(Path(__file__).resolve().parents[1] / "results/tests.pkl", "rb"))
    G["T"] = T


def run(n):
    out = G["work"] / "pixelcheck" / f"{n}.pkl"
    if out.exists():
        return n
    ctx, conf, T = G["ctx"], G["conf"], G["T"]
    g = conf["gate"]
    rng = np.random.default_rng([SEED, zlib.crc32(n.encode()), 303])
    td, trk = ctx.data(n), ctx.track(n)
    mu, v0 = T["R"][n]["mu"], T["obs"][n]
    fc = int(np.digitize(mag(mu), FB))
    var0 = np.diag(v0["C"])
    null = qstat(draw(T["pool"], v0["n"], fc, rng, 100000) * var0**.5, var0)[0]
    offs = null_offsets(td, trk, np.zeros((0, 2)), rng, n=4)
    t0 = min(e.mid for e in td.exps)
    rec = []
    for off in offs:
        m0 = measure(td, as_function(trk, off[1:]), conf["engine"])
        for kind, dm, P in CURVES:
            ph = float(rng.random())
            mids = np.array([(e.mid - t0) * 24 for e in td.exps])
            r = np.asarray(relative_flux(kind if kind != "const" else "sin", mids, 560.52 / 3600, P, ph * mids.max() if kind == "drop" else ph, dm))
            r = r / r.mean()
            rr = {e.key: float(x) for e, x in zip(td.exps, r)}
            tt = draw_true(trk, rng)
            ft = as_function(tt, off[1:])
            pp = predict_pixels(td, ft, DEF)
            img = inject_images(td, pp, lambda e: mu * rr[e.key], rng)
            fit = refit(ctx, td, n, pp, img, ft, trk)
            if fit is None:
                rec.append((kind, dm, P, ph, None))
                continue
            m = slim(measure(td, as_function(fit), conf["engine"], img=img, prep=m0["prep"]))
            v = es.visits(m, g)
            if len(v["f"]) < 3:
                rec.append((kind, dm, P, ph, None))
                continue
            Q = es.constant_fit(v)[0]
            q0 = null if list(v["n"]) == list(v0["n"]) else qstat(draw(T["pool"], v["n"], fc, rng, 100000) * np.diag(v["C"])**.5, np.diag(v["C"]))[0]
            p = float((1 + (q0 >= Q).sum()) / (1 + len(q0)))
            # flux-level probability for the same light curve and accepted exposures
            ok = v["ok"]
            vis = np.array(m["visit"])[ok]
            A = (vis[:, None] == np.array(v["visit"])[None]).astype(float)
            w = 1 / m["var"][ok]
            fv = np.array([(mu * r[ok] * w)[A[:, j] > 0].sum() / w[A[:, j] > 0].sum() for j in range(A.shape[1])])
            var = np.diag(v["C"])
            z = draw(T["pool"], v["n"], fc, rng, 4000) * np.sqrt(np.maximum(var * (1 - 0.25 * (1 - fv / mu)), 1e-12))
            qf = qstat(fv + z, var)[0]
            c = np.quantile(q0, [1 - 0.05 / 428, 0.99, 0.95])
            rec.append((kind, dm, P, ph, dict(p=p, pf=[float((qf > x).mean()) for x in c], ratio=float(np.average((v["f"] / fv))), n=len(fv), fbar=float(mu), slope=float(np.dot(v["f"] - v["f"].mean(), fv - fv.mean()) / max(((fv - fv.mean())**2).sum(), 1e-12)), sxx=float(((fv - fv.mean())**2).sum()))))
    pickle.dump(rec, open(out, "wb"))
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--nobj", type=int, default=120)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    root = Path(__file__).resolve().parents[1]
    conf = yaml.safe_load(open(root / "config/config.yaml"))
    (a.work / "pixelcheck").mkdir(exist_ok=True)
    T = pickle.load(open(root / "results/tests.pkl", "rb"))
    info = {r["target"]: r for r in rows("targets.csv")}
    rng = np.random.default_rng([SEED, 303])
    c = [n for n, r in T["R"].items() if r["status"] == "tested" and info[n]["role"] == "PRIMARY" and r["mu"] > 0]
    mg = np.array([mag(T["R"][n]["mu"]) for n in c])
    names = []                                                     # equal numbers per magnitude quartile
    for q in np.array_split(np.argsort(mg), 4):
        names += [c[i] for i in rng.permutation(q)[:a.nobj // 4]]
    with Pool(a.procs, initializer=init, initargs=(a.work, conf)) as pool:
        for i, _ in enumerate(pool.imap_unordered(run, names), 1):
            if i % 20 == 0:
                print(i, "/", len(names), flush=True)
    L = [(n, *r) for n in names for r in pickle.load(open(a.work / "pixelcheck" / f"{n}.pkl", "rb"))]
    with open(root / "results/injections_variable.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("target shape range_mag period_h phase status p_pixel prob_flux_first prob_flux_p01 prob_flux_p05 flux_ratio slope n_visits".split())
        for n, k, dm, P, ph, d in L:
            w.writerow([n, k, dm, P, round(ph, 4), *(["not_recovered"] + [""] * 7 if d is None else ["ok", f"{d['p']:.6g}", *[round(x, 4) for x in d["pf"]], round(d["ratio"], 4), round(d["slope"], 3), d["n"]])])
    S = {}
    for k, dm, P in CURVES:
        q = [r[5] for r in L if r[1] == k and r[2] == dm and (r[3] == P or k == "drop") and r[5]]
        s = {}
        for i, (nm, c0) in enumerate((("first", 0.05 / 428), ("p01", 0.01), ("p05", 0.05))):
            pf = np.array([d["pf"][i] for d in q])
            s[nm] = dict(pixel=int(sum(d["p"] <= c0 for d in q)), expected=round(float(pf.sum()), 2), sd=round(float((pf * (1 - pf)).sum()**.5), 2))
        x = np.array([d["sxx"] for d in q])
        S[f"{k}_{dm}_{P}"] = dict(n=len(q), failed=sum(1 for r in L if r[1] == k and r[2] == dm and (r[3] == P or k == "drop") and r[5] is None), mean_ratio=round(float(np.mean([d["ratio"] for d in q])), 4),
                                  slope=round(float(np.average([d["slope"] for d in q], weights=x)), 4) if x.sum() > 0 and k != "const" else None, **s)
    json.dump(S, open(root / "results/pixelcheck_summary.json", "w"), indent=1)
    for k, x in S.items():
        print(k, json.dumps(x))


if __name__ == "__main__":
    main()
