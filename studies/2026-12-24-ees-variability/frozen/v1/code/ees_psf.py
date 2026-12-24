"""Effective PSF (pixel-integrated, oversampled) evaluation with cubic-convolution interpolation."""
import numpy as np
from numba import njit

OS = 4                       # nodes per pixel
R = 10                       # pixels
NG = 2 * R * OS + 1          # 81 nodes


@njit(cache=True, fastmath=True)
def _w(t):
    """Catmull-Rom weights for the four neighbours at fractional position t."""
    return (-0.5*t + t*t - 0.5*t**3, 1 - 2.5*t*t + 1.5*t**3, 0.5*t + 2*t*t - 1.5*t**3, -0.5*t*t + 0.5*t**3)


@njit(cache=True, fastmath=True)
def psf_at(g, dx, dy):
    """ePSF value at pixel-centre offset (dx, dy) from the source. Zero beyond the grid."""
    u, v = (dx + R) * OS, (dy + R) * OS
    i, j = int(np.floor(u)), int(np.floor(v))
    if i < 1 or j < 1 or i > NG - 3 or j > NG - 3:
        return 0.0
    a, b = _w(u - i), _w(v - j)
    s = 0.0
    for m in range(4):
        q = 0.0
        for k in range(4):
            q += a[k] * g[j - 1 + m, i - 1 + k]
        s += b[m] * q
    return s


@njit(cache=True, fastmath=True)
def eval_points(g, px, py, xc, yc, tx, ty, nsub):
    """Model at pixels (px, py) of a unit source at (xc, yc) trailed by the vector (tx, ty) px over the exposure."""
    out = np.zeros(len(px))
    for s in range(nsub):
        f = 0.0 if nsub == 1 else (s + 0.5) / nsub - 0.5
        ax, ay = xc + f * tx, yc + f * ty
        for i in range(len(px)):
            out[i] += psf_at(g, px[i] - ax, py[i] - ay)
    return out / nsub


def stamp(g, xc, yc, x0, y0, nx, ny, tx=0.0, ty=0.0, nsub=1):
    yy, xx = np.mgrid[y0:y0 + ny, x0:x0 + nx]
    return eval_points(g, xx.ravel().astype(float), yy.ravel().astype(float), xc, yc, tx, ty, nsub).reshape(ny, nx)


@njit(cache=True, fastmath=True)
def fit_star(g, im, w, xc, yc, f, nit=6):
    """Weighted fit of flux, position and constant background on a stamp whose pixel (0,0) is the origin."""
    ny, nx = im.shape
    h = 0.05
    b = 0.0
    chi = 0.0
    cov = np.zeros((4, 4))
    for _ in range(nit):
        A = np.zeros((4, 4))
        r = np.zeros(4)
        chi = 0.0
        for j in range(ny):
            for i in range(nx):
                if w[j, i] <= 0:
                    continue
                p = psf_at(g, i - xc, j - yc)
                gx = (psf_at(g, i - xc - h, j - yc) - psf_at(g, i - xc + h, j - yc)) / (2 * h)
                gy = (psf_at(g, i - xc, j - yc - h) - psf_at(g, i - xc, j - yc + h)) / (2 * h)
                d = (p, f * gx, f * gy, 1.0)
                z = im[j, i] - f * p - b
                chi += w[j, i] * z * z
                for a in range(4):
                    r[a] += w[j, i] * d[a] * z
                    for c in range(4):
                        A[a, c] += w[j, i] * d[a] * d[c]
        for a in range(4):
            A[a, a] *= 1 + 1e-9
        if not np.linalg.det(A) > 0:
            return f, xc, yc, b, np.nan, cov
        cov = np.linalg.inv(A)
        s = cov @ r
        f += s[0]
        xc += max(-0.5, min(0.5, s[1]))
        yc += max(-0.5, min(0.5, s[2]))
        b += s[3]
        if abs(s[1]) + abs(s[2]) < 1e-4:
            break
    return f, xc, yc, b, chi, cov
