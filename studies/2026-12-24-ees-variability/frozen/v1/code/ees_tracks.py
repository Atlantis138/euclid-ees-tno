"""Target tracks, leave-one-visit-out tracks, and parallel empty tracks on the same exposures."""
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from ees_geom import D2R, Frames, Observer, Track, rows
from ees_scene import TargetData
from s02_coverage import reported


class Context:
    def __init__(self, work, cov, calib=True):
        self.work = Path(work)
        self.cov = defaultdict(list)
        for r in csv.DictReader(open(cov)):
            if r["quad"] != "0":
                self.cov[r["target"]].append(r)
        self.pos = defaultdict(list)
        for r in rows("positions.csv"):
            self.pos[r["target"]].append(r)
        self.info = {r["target"]: r for r in rows("targets.csv")}
        self.obs = _observer(self.work)
        self.psf = np.load(self.work / "psf" / "psf_quad.npz")["G"]
        self.shifts = json.load(open(self.work / "shifts.json"))
        self.zp = {}
        p = self.work / "zeropoints.json"
        if calib and p.exists():
            for k, v in json.load(open(p))["factor"].items():
                a, b, c = k.split("_")
                self.zp[(a, int(b), int(c))] = v

    def data(self, name):
        sh = {k: v[:2] for k, v in self.shifts.get(name, {}).items() if v[2] >= 5}
        return TargetData(self.work, name, self.cov[name], self.psf, self.zp, sh)

    def track(self, name, drop_visit=None, gamma=None, rows_=None):
        """Motion fit to the reported positions, each shifted into the registered frame of its exposure."""
        rs = [r for r in (rows_ or self.pos[name]) if r["visit"] != drop_visit]
        if len(rs) < 2 or len({r["visit"] for r in rs}) < 2:
            return None
        t, ra, dec, cov = reported(rs)
        sh = self.shifts.get(name, {})
        for i, r in enumerate(rs):
            v = np.array([sh[f"{r['visit']}_{d}"][:2] for d in r["dithers"] if f"{r['visit']}_{d}" in sh and sh[f"{r['visit']}_{d}"][2] >= 5])
            if len(v):
                ra[i] += v[:, 0].mean() / 3600 / np.cos(dec[i] * D2R)
                dec[i] += v[:, 1].mean() / 3600
        g = dict(gamma0=0.025, sgamma=0.015) if gamma is None else dict(gamma0=gamma[0], sgamma=gamma[1])
        return Track(self.obs, t, ra, dec, cov, **g)


def _observer(work):
    import pickle
    p = Path(work) / "observer.pkl"
    if p.exists():
        return pickle.load(open(p, "rb"))
    o = Observer(Frames(work))
    pickle.dump(o, open(p, "wb"))
    return o


def as_function(trk, off=(0.0, 0.0)):
    """t -> (ra, dec, (v_east, v_north) arcsec/h), displaced by a constant sky offset in arcsec."""
    def f(t):
        ra, dec, _ = trk.predict(t)
        v = trk.velocity(t)
        return ra + off[0] / 3600 / np.cos(dec * D2R), dec + off[1] / 3600, (float(v[0]), float(v[1]))
    return f


def null_offsets(td, trk, others, rng, n=12, step=4.5, amax=70.0, bs=(0.0, 6.0, -6.0, 12.0, -12.0), edge=9.0, sep=4.0):
    """Constant sky offsets that keep (nearly) all exposures of the real track. Sorted by retained coverage."""
    f = as_function(trk)
    P = []
    for e in td.exps:
        ra, dec, _ = f(e.mid)
        a = td.sky2pix(e, np.array([ra, ra + 1 / 3600 / np.cos(dec * D2R), ra]), np.array([dec, dec, dec + 1 / 3600]))
        J = np.array([[a[0][1] - a[0][0], a[0][2] - a[0][0]], [a[1][1] - a[1][0], a[1][2] - a[1][0]]])
        P.append((a[0][0], a[1][0], J, e.ny))
    J0 = P[0][2]
    u = np.linalg.solve(J0, [1.0, 0.0])
    u /= np.hypot(*u)                                     # sky direction of detector rows
    v = np.array([-u[1], u[0]])
    real = [min(x, y, 2047 - x, ny - 1 - y) >= edge for x, y, J, ny in P]
    nreal = max(sum(real), 1)
    cand = []
    for a in np.arange(-amax, amax + 0.1, step):
        for b in bs:
            if np.hypot(a, b) < 4.4:
                continue
            o = a * u + b * v
            k = 0
            for (x, y, J, ny), rr in zip(P, real):
                dx, dy = J @ o
                k += rr and min(x + dx, y + dy, 2047 - x - dx, ny - 1 - y - dy) >= edge
            cand.append((k / nreal, o[0], o[1]))
    cand = [c for c in cand if c[0] >= 0.6]
    order = sorted(range(len(cand)), key=lambda i: (-round(cand[i][0], 2), rng.random()))
    out = []
    tm = [e.mid for e in td.exps]
    base = np.array([f(t)[:2] for t in tm])
    others = np.vstack([others, base]) if len(others) else base          # also keep clear of the target itself at other times
    for i in order:
        c = cand[i]
        if any(np.hypot(c[1] - p[1], c[2] - p[2]) < sep for p in out):
            continue
        cd = np.cos(base[0, 1] * D2R)
        if len(others):
            q = base + np.array([c[1] / 3600 / cd, c[2] / 3600])
            d = np.min(np.hypot((q[:, None, 0] - others[None, :, 0]) * cd, q[:, None, 1] - others[None, :, 1])) * 3600
            if d < 2.0:
                continue
        out.append(c)
        if len(out) == n:
            break
    return out
