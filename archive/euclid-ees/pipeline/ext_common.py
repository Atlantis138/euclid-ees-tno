"""Shared geometry for the external verification (PLAN_EXT.md).

* Observer positions: heliocentric ICRF (equatorial) vectors in AU, from Horizons
  (Euclid = -680; Earth geocentre = 399; DECam site via the W84@399 centre).
* Linear-motion model (PLAN_EXT B4): for a trial distance Delta at the first
  Euclid epoch the body is put on the Euclid line of sight at that distance and
  moves on a straight line (heliocentric), radial velocity 0.  Its 2 position +
  2 tangential-velocity parameters are fitted to the Euclid stack positions.
  Light time is included.  Predictions for any observer follow.
"""
import json
import os

import numpy as np

from common import HORIZONS, WORK, get, load

C_AU_D = 173.144632674       # speed of light, AU/day
AS = 206264.806
EUCLID_SIGMA = dict(A=120.0, B=4.8, SYS=13.0, SN10=25.77)   # PHASE0 error model (mas), D5


def _hz_vectors(cmd, center, start, stop, step):
    q = {"format": "json", "COMMAND": f"'{cmd}'", "CENTER": f"'{center}'", "EPHEM_TYPE": "VECTORS",
         "START_TIME": f"'{start}'", "STOP_TIME": f"'{stop}'", "STEP_SIZE": f"'{step}'",
         "REF_PLANE": "FRAME", "REF_SYSTEM": "ICRF", "OUT_UNITS": "AU-D", "VEC_TABLE": "2",
         "VEC_CORR": "NONE", "CSV_FORMAT": "YES", "TIME_TYPE": "UT", "OBJ_DATA": "NO"}
    import urllib.parse
    raw = json.loads(get(HORIZONS + "?" + urllib.parse.urlencode(q)).decode())["result"]
    body = raw.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    rows = [[x.strip() for x in l.split(",")] for l in body]
    jd = np.array([float(r[0]) for r in rows])
    xyz = np.array([[float(r[2]), float(r[3]), float(r[4])] for r in rows])
    return jd, xyz


class Observers:
    """Heliocentric positions (AU, ICRF) of Euclid, geocentre and the DECam site, UTC JD grid."""

    def __init__(self, start="2023-12-15", stop="2024-01-12", step="20m"):
        p = os.path.join(WORK, f"obsvec_{start}_{stop}_{step}.npz")
        if os.path.exists(p):
            z = np.load(p)
            self.jd, self.E, self.G, self.W = z["jd"], z["E"], z["G"], z["W"]
        else:
            jd, E = _hz_vectors("-680", "500@10", start, stop, step)
            _, G = _hz_vectors("399", "500@10", start, stop, step)
            _, EW = _hz_vectors("-680", "W84@399", start, stop, step)   # Euclid relative to DECam site
            W = E - EW
            np.savez(p, jd=jd, E=E, G=G, W=W)
            self.jd, self.E, self.G, self.W = jd, E, G, W

    def pos(self, who, jd):
        arr = dict(euclid=self.E, geo=self.G, w84=self.W)[who]
        jd = np.atleast_1d(np.asarray(jd, float))
        from scipy.interpolate import CubicSpline
        out = np.empty((len(jd), 3))
        for k in range(3):
            out[:, k] = CubicSpline(self.jd, arr[:, k])(jd)
        return out


def radec_to_u(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


def u_to_radec(u):
    u = u / np.linalg.norm(u, axis=-1, keepdims=True)
    return np.degrees(np.arctan2(u[..., 1], u[..., 0])) % 360, np.degrees(np.arcsin(u[..., 2]))


def tangent_basis(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    e = np.array([-np.sin(a), np.cos(a), 0.0])
    n = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    return e, n


def euclid_sigma_mas(mag):
    snr = 10 * 10 ** (-0.4 * (np.asarray(mag) - EUCLID_SIGMA["SN10"]))
    return np.sqrt((EUCLID_SIGMA["A"] / snr) ** 2 + EUCLID_SIGMA["B"] ** 2 + EUCLID_SIGMA["SYS"] ** 2)


class LinearBody:
    """Straight-line heliocentric motion, light-time corrected. p = (dxi, deta, vxi, veta):
    position offset (arcsec) of the t0 line of sight from the reference direction, and the
    tangential heliocentric velocity (AU/day) along the reference basis vectors."""

    def __init__(self, obs, t0, ra0, dec0, delta, vr=0.0):
        self.obs, self.t0, self.delta, self.vr = obs, t0, delta, vr
        self.u0 = radec_to_u(ra0, dec0)
        self.e, self.n = tangent_basis(ra0, dec0)
        self.rE0 = obs.pos("euclid", t0)[0]

    def state(self, p):
        u = self.u0 + (p[0] * self.e + p[1] * self.n) / AS
        u = u / np.linalg.norm(u)
        X0 = self.rE0 + self.delta * u
        V = p[2] * self.e + p[3] * self.n + self.vr * self.u0
        return X0, V

    def radec(self, p, who, jd):
        X0, V = self.state(p)
        jd = np.atleast_1d(jd)
        R = self.obs.pos(who, jd)
        tau = np.zeros(len(jd))
        for _ in range(3):
            X = X0 + V * (jd - tau - self.t0)[:, None]
            tau = np.linalg.norm(X - R, axis=1) / C_AU_D
        X = X0 + V * (jd - tau - self.t0)[:, None]
        return u_to_radec(X - R)


def offsets(ra, dec, ra0, dec0):
    """Gnomonic-ish small offsets (arcsec) of (ra,dec) from (ra0,dec0)."""
    return ((np.asarray(ra) - ra0 + 540) % 360 - 180) * np.cos(np.radians(dec0)) * 3600, (np.asarray(dec) - dec0) * 3600


def fit_track(obs, track, delta, vr=0.0):
    """Fit LinearBody to a page.json track at trial distance delta (AU).
    Returns (body, p, cov, chi2, dof)."""
    ep = track["epochs"]
    jd = np.array([e["jd"] for e in ep])
    ra = np.array([e["ra"] for e in ep])
    de = np.array([e["dec"] for e in ep])
    sig = euclid_sigma_mas(np.array([e["mag"] for e in ep])) / 1000.0
    b = LinearBody(obs, jd[0], ra[0], de[0], delta, vr)
    ox, oy = offsets(ra, de, ra[0], de[0])
    # initial velocity guess: observed rate * delta (AU/day per arcsec/day) - plus observer velocity term
    p = np.zeros(4)
    # rough tangential velocity from the observed motion, then refine by Gauss-Newton
    rate = np.polyfit(jd - jd[0], ox, 1)[0], np.polyfit(jd - jd[0], oy, 1)[0]   # arcsec/day
    rE = obs.pos("euclid", jd[[0, -1]])
    vE = (rE[1] - rE[0]) / (jd[-1] - jd[0])
    p[2] = rate[0] / AS * delta + vE @ b.e
    p[3] = rate[1] / AS * delta + vE @ b.n

    def model(p):
        r, d = b.radec(p, "euclid", jd)
        return np.concatenate(offsets(r, d, ra[0], de[0]))

    y = np.concatenate([ox, oy])
    w = 1 / np.concatenate([sig, sig])
    for _ in range(8):
        m = model(p)
        J = np.empty((len(y), 4))
        for k, h in enumerate([1e-3, 1e-3, 1e-8, 1e-8]):
            dp = np.zeros(4)
            dp[k] = h
            J[:, k] = (model(p + dp) - m) / h
        A = J * w[:, None]
        r = (y - m) * w
        step, *_ = np.linalg.lstsq(A, r, rcond=None)
        p = p + step
        if np.all(np.abs(step[:2]) < 1e-6):
            break
    m = model(p)
    J = np.empty((len(y), 4))
    for k, h in enumerate([1e-3, 1e-3, 1e-8, 1e-8]):
        dp = np.zeros(4)
        dp[k] = h
        J[:, k] = (model(p + dp) - m) / h
    A = J * w[:, None]
    cov = np.linalg.inv(A.T @ A)
    chi2 = float(np.sum(((y - m) * w) ** 2))
    return b, p, cov, chi2, len(y) - 4


def predict(body, p, cov, who, jd):
    """Predicted (ra, dec) arrays for observer `who` at jd, and the 2x2 covariance (arcsec^2,
    in the local east/north offsets) of each prediction from the fit covariance."""
    jd = np.atleast_1d(jd)
    ra, de = body.radec(p, who, jd)
    covs = []
    for i in range(len(jd)):
        J = np.empty((2, 4))
        for k, h in enumerate([1e-3, 1e-3, 1e-8, 1e-8]):
            dp = np.zeros(4)
            dp[k] = h
            r2, d2 = body.radec(p + dp, who, jd[i:i + 1])
            J[:, k] = np.array(offsets(r2, d2, ra[i], de[i])).ravel() / h
        covs.append(J @ cov @ J.T)
    return ra, de, np.array(covs)


def tracks():
    return {t["n"]: t for t in load("page.json")["tracks"]}
