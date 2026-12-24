"""Independent cross-check: fixed 2.5 px aperture, 6-12 px sky annulus, same-sky static reference from other visits.

Shares the pixels, WCS and motion fit with the PSF method, but no PSF fit, scene model or pixel clipping.
"""
import numpy as np

from ees_geom import D2R
from ees_psf import eval_points
from ees_scene import FL_OBJ


def weights(x, y, xx, yy, r, n=10):
    s = (np.arange(n) + 0.5) / n - 0.5
    u, v = (xx - x)[:, None, None] + s[None, :, None], (yy - y)[:, None, None] + s[None, None, :]
    return ((u**2 + v**2) < r * r).mean((1, 2))


def aper(e, x, y, r=2.5, img=None):
    """Aperture flux and variance (ADU). NaN if any pixel in the aperture is invalid or the annulus is too empty."""
    if min(x, y, 2047 - x, e.ny - 1 - y) < 13:
        return np.nan, np.nan
    ix, iy = int(round(x)), int(round(y))
    s = np.s_[iy - 13:iy + 14, ix - 13:ix + 14]
    im = e.sci[s].astype(float)
    if im.shape != (27, 27):
        return np.nan, np.nan
    if img is not None:
        sl, m = img
        yy0, xx0 = sl[0].start - (iy - 13), sl[1].start - (ix - 13)
        for j in range(m.shape[0]):
            for i in range(m.shape[1]):
                if 0 <= yy0 + j < 27 and 0 <= xx0 + i < 27:
                    im[yy0 + j, xx0 + i] += m[j, i]
    bad, fl = e.bad[s], e.flg[s]
    yy, xx = np.mgrid[iy - 13:iy + 14, ix - 13:ix + 14]
    d = np.hypot(xx - x, yy - y)
    c = d < r + 0.8
    w = weights(x, y, xx[c].astype(float), yy[c].astype(float), r)
    if np.any(bad[c] & (w > 0)):
        return np.nan, np.nan
    an = (d >= 6) & (d <= 12) & ~bad & ((fl & FL_OBJ) == 0)
    if an.sum() < 60:
        an = (d >= 6) & (d <= 12) & ~bad
        if an.sum() < 60:
            return np.nan, np.nan
    v = im[an]
    rms = float(np.median(e.rms[s][an]))
    m = np.median(v)
    for _ in range(4):
        q = np.abs(v - m) < 2.5 * rms
        if q.sum() < 40:
            return np.nan, np.nan
        m = v[q].mean()
    f = float((w * (im[c] - m)).sum())
    return f, float(rms**2 * ((w**2).sum() + w.sum()**2 / q.sum()))


def measure_aperture(td, P, img=None, r=2.5, far=9.0, fbar=0.0):
    """Static-subtracted aperture fluxes (microJy, corrected to total with the model aperture fraction)."""
    n = len(td.exps)
    f, v, st, nref = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan), np.zeros(n, int)
    for i, e in enumerate(td.exps):
        if P[i][4] < 13:
            continue
        a, va = aper(e, P[i][0], P[i][1], r, None if img is None else img.get(i))
        if not np.isfinite(a):
            continue
        R = []
        for j, g in enumerate(td.exps):
            if g.visit == e.visit:
                continue
            x, y = td.sky2pix(g, P[i][5], P[i][6])
            if np.hypot(x - P[j][0], y - P[j][1]) < far:
                continue
            b, vb = aper(g, float(x), float(y), r)
            if np.isfinite(b):
                R.append((b * g.scale, vb * g.scale**2))
        yy, xx = np.mgrid[int(P[i][1]) - 5:int(P[i][1]) + 7, int(P[i][0]) - 5:int(P[i][0]) + 7]
        yy, xx = yy.ravel().astype(float), xx.ravel().astype(float)
        ee = float((weights(P[i][0], P[i][1], xx, yy, r) * eval_points(e.psf, xx, yy, *P[i][:4], 5)).sum())
        s, vs = 0.0, 0.0
        if len(R) >= 2:
            R = np.array(R)
            md = np.median(R[:, 0])
            k = np.abs(R[:, 0] - md) < 4 * np.sqrt(R[:, 1])
            if k.sum() >= 2:
                s, vs = float(np.average(R[k, 0], weights=1 / R[k, 1])), float(1 / (1 / R[k, 1]).sum())
                nref[i] = int(k.sum())
        f[i] = (a * e.scale - s) / ee
        v[i] = (va * e.scale**2 + vs) / ee**2 + max(fbar, 0) * e.scale / e.gain / ee
        st[i] = s
    return dict(flux=f, var=v, static=st, nref=nref)
