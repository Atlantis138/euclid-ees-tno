"""Measure the real targets with the frozen engine and store the result without printing any flux.

Variants per target: main (all reported positions), lovo (each visit measured on a motion fit that omits that visit's
positions), cv (no parallax curvature), noscene (no static template), aper (independent aperture method).
Output: WORK/targets/<target>.pkl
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

from ees_aper import measure_aperture
from ees_geom import rows
from ees_scene import measure, predict_pixels
from ees_tracks import Context, as_function
from s08_controls import slim

CTX = None


def init(work, cov, cfg):
    global CTX, CFG
    CTX = Context(work, cov)
    CFG = cfg


def track_info(td, trk):
    o = []
    for e in td.exps:
        ra, dec, c = trk.predict(e.mid)
        v = trk.velocity(e.mid)
        o.append([ra, dec, c[0, 0], c[0, 1], c[1, 1], v[0], v[1]])
    return np.array(o)


def run(args):
    name, out = args
    p = out / f"{name}.pkl"
    if p.exists():
        return name, 0.0
    t0 = time.time()
    td = CTX.data(name)
    trk = CTX.track(name)
    f = as_function(trk)
    m = measure(td, f, CFG)
    R = dict(name=name, main=slim(m), track=track_info(td, trk), chi2=trk.chi2, dof=trk.dof, rate=trk.rate, gamma=(float(trk.par[4]), float(trk.cov[4, 4]**.5)))
    R["dither"] = [e.dither for e in td.exps]
    R["cosmic"] = [e.cosmic for e in td.exps]
    R["crreg"] = [e.crreg for e in td.exps]
    R["lovo"] = {}
    for v in dict.fromkeys(e.visit for e in td.exps):
        if v not in {r["visit"] for r in CTX.pos[name]}:
            continue
        t2 = CTX.track(name, drop_visit=v)
        if t2 is None:
            continue
        a = track_info(td, t2)
        q = [i for i, e in enumerate(td.exps) if e.visit == v]
        r = slim(measure(td, as_function(t2), CFG))
        R["lovo"][v] = dict(track=a[q], idx=q, status=r["status"][q], flux=r["flux"][q], var=r["var"][q], cov=r["cov"][np.ix_(q, q)], chi=r["chi"][q])
    t3 = CTX.track(name, gamma=(0.0, 1e-6))
    R["cv"] = slim(measure(td, as_function(t3), CFG))
    R["cv_chi2"] = t3.chi2
    c = dict(CFG or {})
    c["use_scene"] = False
    R["noscene"] = slim(measure(td, f, c))
    R["aper"] = measure_aperture(td, predict_pixels(td, f), fbar=m["fbar"])
    R["seconds"] = time.time() - t0
    tmp = p.with_suffix(".part")
    pickle.dump(R, open(tmp, "wb"))
    os.replace(tmp, p)
    return name, time.time() - t0


def main():
    import yaml
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--cov", type=Path, default=Path(__file__).resolve().parents[1] / "results/coverage_geom.csv")
    ap.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "config/config.yaml")
    ap.add_argument("--roles", default="PILOT")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config))["engine"] if a.config.exists() else None
    out = a.work / "targets"
    out.mkdir(exist_ok=True)
    names = [r["target"] for r in rows("targets.csv") if r["role"] in a.roles.split(",")]
    names = sorted(names, key=lambda n: zlib.crc32(f"order{n}".encode()))
    t0 = time.time()
    with Pool(a.procs, initializer=init, initargs=(a.work, a.cov, cfg)) as pool:
        for i, (n, s) in enumerate(pool.imap_unordered(run, [(n, out) for n in names]), 1):
            if i % 25 == 0 or i == len(names):
                print(i, "/", len(names), f"wall {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
