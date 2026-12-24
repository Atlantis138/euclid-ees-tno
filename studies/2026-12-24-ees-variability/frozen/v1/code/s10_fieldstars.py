"""Real constant sources as controls: faint isolated field stars measured with the same forced photometry.

Injected sources share the photometric PSF, so they cannot reveal PSF mismatch, flat-field or charge-transfer errors.
Compact isolated static sources of VIS 22.5-25.8 seen in >= 3 visits are therefore treated as targets on a static track
(mean registered position, engine without static template). Quasars and variable stars may contribute a tail.
Output: WORK/controls/fieldstars.pkl
"""
import argparse
import os
import pickle
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

from ees_geom import D2R, rows
from ees_scene import measure
from ees_tracks import Context
from s08_controls import slim


def init(work, cov):
    global CTX
    CTX = Context(work, cov)


def run(name):
    z = np.load(CTX.work / "sources" / f"{name}.npz", allow_pickle=False)
    t, C = z["tab"], {k: i for i, k in enumerate(z["cols"])}
    keys = [str(k) for k in z["keys"]]
    sh = np.array([CTX.shifts[name].get(k, [0, 0, 0])[:2] for k in keys])
    ra = t[:, C["ra"]] + sh[t[:, 0].astype(int), 0] / 3600 / np.cos(t[:, C["dec"]] * D2R)
    dec = t[:, C["dec"]] + sh[t[:, 0].astype(int), 1] / 3600
    flux = t[:, C["f3"]] * 0.00113
    mag = 23.9 - 2.5 * np.log10(np.maximum(flux, 1e-5))
    conc = t[:, C["f1"]] / t[:, C["f3"]]
    sn = t[:, C["f1"]] / t[:, C["e1"]]
    vis = np.array([k.split("_")[0] for k in keys])[t[:, 0].astype(int)]
    cd = np.cos(np.median(dec) * D2R)
    xy = np.column_stack([ra * cd, dec]) * 3600
    from scipy.spatial import cKDTree
    tr = cKDTree(xy)
    seed = np.where((sn > 9) & (t[:, C["nbad3"]] == 0) & (mag > 22.3) & (mag < 26) & (t[:, C["fr50"]] < 1.45) & (t[:, C["fr50"]] > 0.8))[0]
    used = np.zeros(len(t), bool)
    cand = []
    for i in seed:
        if used[i]:
            continue
        q = np.array(tr.query_ball_point(xy[i], 0.15))
        used[q] = True
        if len(set(vis[q])) < 3 or len(q) < 6:
            continue
        g = q[t[q, C["nbad3"]] == 0]
        if len(g) < 6:
            continue
        fr, cc = np.median(t[g, C["fr50"]]), np.median(conc[g])
        el = np.median(t[g, C["b"]] / t[g, C["a"]])
        if not (fr < 1.25 and cc > 0.72 and el > 0.7):
            continue
        # isolation in the merged list: no other source within 1.2 arcsec above 3 % of the flux
        nb = np.array(tr.query_ball_point(xy[i], 1.2))
        nb = nb[np.hypot(*(xy[nb] - xy[i]).T) > 0.2]
        if len(nb) and np.any(t[nb, C["f3"]] > 0.03 * np.median(t[g, C["f3"]])):
            continue
        w = 1 / t[g, C["xerr"]]**2
        cand.append((float(np.average(ra[g], weights=w)), float(np.average(dec[g], weights=w)), float(np.median(mag[g])), float(fr), float(cc), len(set(vis[q]))))
    if not cand:
        return []
    cand = sorted(cand, key=lambda c: -c[2])[:6]                    # the faintest ones, up to six per field
    td = CTX.data(name)
    out = []
    for c in cand:
        m = slim(measure(td, lambda tm: (c[0], c[1], (0.0, 0.0)), dict(use_scene=False)))
        out.append(dict(target=name, ra=c[0], dec=c[1], mag=c[2], fr50=c[3], conc=c[4], nvis=c[5], m=m))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--cov", type=Path, default=Path(__file__).resolve().parents[1] / "results/coverage_geom.csv")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    names = [r["target"] for r in rows("targets.csv")][:a.limit]
    L = []
    with Pool(a.procs, initializer=init, initargs=(a.work, a.cov)) as pool:
        for i, r in enumerate(pool.imap_unordered(run, names), 1):
            L += r
            if i % 50 == 0 or i == len(names):
                print(i, "/", len(names), len(L), flush=True)
    pickle.dump(L, open(a.work / "controls" / "fieldstars.pkl", "wb"))


if __name__ == "__main__":
    main()
