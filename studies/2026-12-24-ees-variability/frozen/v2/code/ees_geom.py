"""Geometry: TPV quadrant WCS from cached headers, observer positions, motion fits."""
import csv
import json
from datetime import datetime
from functools import lru_cache
from pathlib import Path

import numpy as np

PKG = Path(__file__).resolve().parents[1] / "input_package"
NX, NY = 2048, 2066
AS = 3600.0
D2R = np.pi / 180
AU_KM = 1.495978707e8
T_OFF_S = 9.64            # ADES convention of the collaboration files; the 2025 repository used 9.3 s


def rows(name):
    with open(PKG / "data" / name) as f:
        return list(csv.DictReader(f))


def mjd(s):
    return datetime.fromisoformat(s.replace("Z", "+00:00")).timestamp() / 86400 + 40587


class QuadWCS:
    """TAN+TPV (cubic) world coordinates. Pixels are zero-based."""

    def __init__(self, h):
        assert h["CTYPE1"] == "RA---TPV" and h["CTYPE2"] == "DEC--TPV"
        self.cd = np.array([[h["CD1_1"], h["CD1_2"]], [h["CD2_1"], h["CD2_2"]]], float)
        self.ci = np.linalg.inv(self.cd)
        self.p0 = np.array([h["CRPIX1"] - 1, h["CRPIX2"] - 1], float)
        self.a0, self.d0 = h["CRVAL1"] * D2R, h["CRVAL2"] * D2R
        self.pv1 = [float(h.get(f"PV1_{i}", 1.0 if i == 1 else 0.0)) for i in range(11)]
        self.pv2 = [float(h.get(f"PV2_{i}", 1.0 if i == 1 else 0.0)) for i in range(11)]

    def _pv(self, x, y):
        a, b = self.pv1, self.pv2
        r = np.hypot(x, y)
        u = a[0] + a[1]*x + a[2]*y + a[3]*r + a[4]*x*x + a[5]*x*y + a[6]*y*y + a[7]*x**3 + a[8]*x*x*y + a[9]*x*y*y + a[10]*y**3
        v = b[0] + b[1]*y + b[2]*x + b[3]*r + b[4]*y*y + b[5]*x*y + b[6]*x*x + b[7]*y**3 + b[8]*y*y*x + b[9]*y*x*x + b[10]*x**3
        return u, v

    def pix2sky(self, px, py):
        dx, dy = np.asarray(px, float) - self.p0[0], np.asarray(py, float) - self.p0[1]
        x = self.cd[0, 0]*dx + self.cd[0, 1]*dy
        y = self.cd[1, 0]*dx + self.cd[1, 1]*dy
        u, v = self._pv(x, y)
        u, v = u * D2R, v * D2R
        sd, cd = np.sin(self.d0), np.cos(self.d0)
        den = cd - v * sd
        ra = self.a0 + np.arctan2(u, den)
        dec = np.arctan2((sd + v * cd), np.hypot(u, den))
        return ra / D2R, dec / D2R

    def sky2pix(self, ra, dec):
        a, d = np.asarray(ra, float) * D2R - self.a0, np.asarray(dec, float) * D2R
        sd, cd = np.sin(self.d0), np.cos(self.d0)
        den = sd * np.sin(d) + cd * np.cos(d) * np.cos(a)
        u = np.cos(d) * np.sin(a) / den / D2R
        v = (cd * np.sin(d) - sd * np.cos(d) * np.cos(a)) / den / D2R
        x, y = u.copy() if hasattr(u, "copy") else u, v.copy() if hasattr(v, "copy") else v
        for _ in range(8):                      # fixed point; distortion is < 1 %
            uu, vv = self._pv(x, y)
            x, y = x - (uu - u), y - (vv - v)
        px = self.ci[0, 0]*x + self.ci[0, 1]*y + self.p0[0]
        py = self.ci[1, 0]*x + self.ci[1, 1]*y + self.p0[1]
        return px, py


class Frames:
    """All 593 long exposures with their real quadrant headers."""

    def __init__(self, work):
        self.work = Path(work)
        self.rec = {}
        for p in sorted((self.work / "headers").glob("*.json")):
            r = json.loads(p.read_text())
            self.rec[(r["visit"], r["dither"])] = r
        self.keys = sorted(self.rec, key=lambda k: self.rec[k]["primary"]["MJD-OBS"])
        self.start = {k: float(r["primary"]["MJD-OBS"]) for k, r in self.rec.items()}
        self.exp = {k: float(r["primary"]["EXPTIME"]) for k, r in self.rec.items()}
        self.mid = {k: self.start[k] + (self.exp[k] / 2 + T_OFF_S) / 86400 for k in self.rec}
        c = {}
        for k, r in self.rec.items():
            c[k] = np.array([[q["CRVAL1"], q["CRVAL2"]] for q in r["quads"]])
        self.centres = c

    @lru_cache(maxsize=20000)
    def wcs(self, key, q):
        return QuadWCS(self.rec[key]["quads"][q - 1])

    def head(self, key, q):
        return self.rec[key]["quads"][q - 1]

    def locate(self, key, ra, dec, margin=0.0):
        """Quadrants of exposure `key` containing (ra, dec): list of (q, x, y, edge) sorted by edge distance."""
        c = self.centres[key]
        d = np.hypot((c[:, 0] - ra) * np.cos(dec * D2R), c[:, 1] - dec)
        out = []
        for i in np.where(d < 0.046 + margin * 2.8e-5)[0]:
            x, y = self.wcs(key, i + 1).sky2pix(ra, dec)
            e = float(min(x, y, NX - 1 - x, NY - 1 - y))
            if e >= -margin:
                out.append((int(i + 1), float(x), float(y), e))
        return sorted(out, key=lambda t: -t[3])


class Observer:
    """Barycentric position of Euclid (AU, ICRS): ERFA Earth + geocentric header state."""

    def __init__(self, frames):
        from astropy.coordinates import get_body_barycentric
        from astropy.time import Time
        t = np.array([frames.mid[k] for k in frames.keys])
        g = np.array([[frames.rec[k]["primary"][f"POS_{c}"] for c in "XYZ"] for k in frames.keys], float) / AU_KM
        self.t0 = t.mean()
        self.pg = [np.polyfit(t - self.t0, g[:, i], 4) for i in range(3)]
        self.geo_resid_km = float(max(np.abs(np.polyval(self.pg[i], t - self.t0) - g[:, i]).max() for i in range(3)) * AU_KM)
        tt = np.linspace(t.min() - 2, t.max() + 2, 400)
        e = get_body_barycentric("earth", Time(tt, format="mjd", scale="utc")).xyz.to_value("AU")
        self.pe = [np.polyfit(tt - self.t0, e[i], 6) for i in range(3)]

    def pos(self, t):
        z = np.asarray(t, float) - self.t0
        return np.array([np.polyval(self.pe[i], z) + np.polyval(self.pg[i], z) for i in range(3)])

    def vel(self, t):
        z = np.asarray(t, float) - self.t0
        return np.array([np.polyval(np.polyder(self.pe[i]), z) + np.polyval(np.polyder(self.pg[i]), z) for i in range(3)])


def tangent(ra0, dec0):
    a, d = ra0 * D2R, dec0 * D2R
    e = np.array([-np.sin(a), np.cos(a), 0.0])
    n = np.array([-np.cos(a) * np.sin(d), -np.sin(a) * np.sin(d), np.cos(d)])
    p = np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    return e, n, p


def to_plane(ra, dec, ra0, dec0):
    e, n, p = tangent(ra0, dec0)
    a, d = np.asarray(ra) * D2R, np.asarray(dec) * D2R
    v = np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    z = np.tensordot(p, v, 1)
    return np.tensordot(e, v, 1) / z / D2R * AS, np.tensordot(n, v, 1) / z / D2R * AS


def from_plane(x, y, ra0, dec0):
    e, n, p = tangent(ra0, dec0)
    x, y = np.asarray(x) / AS * D2R, np.asarray(y) / AS * D2R
    v = p[:, None] + e[:, None] * np.atleast_1d(x) + n[:, None] * np.atleast_1d(y)
    v /= np.linalg.norm(v, axis=0)
    return np.arctan2(v[1], v[0]) / D2R % 360, np.arcsin(v[2]) / D2R


class Track:
    """Five-parameter local motion: position, rate and inverse distance (parallax curvature).

    theta(t) = th0 + rate * h - gamma * [O(t) - O(t0) - O'(t0)(t - t0)]_perp ,  gamma = 1/Delta [1/AU].
    gamma carries a Gaussian prior; it is a location device and is never quoted as a distance.
    """

    def __init__(self, obs, t, ra, dec, cov, gamma0=0.025, sgamma=0.015):
        self.obs = obs
        t = np.asarray(t, float)
        self.t0 = float(t.mean())
        self.ra0, self.dec0 = float(np.mean(ra)), float(np.mean(dec))
        self.e, self.n, _ = tangent(self.ra0, self.dec0)
        self.o0, self.v0 = obs.pos(self.t0), obs.vel(self.t0)
        x, y = to_plane(ra, dec, self.ra0, self.dec0)
        A, b, W = [], [], []
        for i in range(len(t)):
            D = self.design(t[i])
            w = np.linalg.inv(cov[i])
            A.append(D), b.append([x[i], y[i]]), W.append(w)
        N = np.zeros((5, 5))
        r = np.zeros(5)
        N[4, 4] += 1 / sgamma**2
        r[4] += gamma0 / sgamma**2
        for D, z, w in zip(A, b, W):
            N += D.T @ w @ D
            r += D.T @ w @ np.array(z)
        self.cov = np.linalg.inv(N)
        self.par = self.cov @ r
        res = np.array([np.array(z) - D @ self.par for D, z in zip(A, b)])
        self.res = res
        self.chi2 = float(sum(q @ w @ q for q, w in zip(res, W)))
        self.dof = 2 * len(t) - 5 + 1
        self.npos = len(t)

    def design(self, t):
        h = (t - self.t0) * 24
        dO = self.obs.pos(t) - self.o0 - self.v0 * (t - self.t0)
        px, py = -(dO @ self.e) / D2R * AS, -(dO @ self.n) / D2R * AS
        return np.array([[1, h, 0, 0, px], [0, 0, 1, h, py]])

    @property
    def rate(self):
        return float(self.par[1]), float(self.par[3])

    def predict(self, t):
        """(ra, dec, 2x2 covariance in arcsec^2)."""
        D = self.design(t)
        p = D @ self.par
        ra, dec = from_plane(p[0], p[1], self.ra0, self.dec0)
        return float(ra[0]), float(dec[0]), D @ self.cov @ D.T

    def velocity(self, t):
        """Instantaneous rate, arcsec/h (east, north)."""
        h = 0.05
        a, b = self.design(t - h / 24) @ self.par, self.design(t + h / 24) @ self.par
        return (b - a) / (2 * h)
