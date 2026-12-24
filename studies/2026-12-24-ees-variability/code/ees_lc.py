"""Light-curve models in flux, integrated over each shutter interval. P is the photometric repeat time in hours."""
import numpy as np


def amp(dm):
    """Relative flux amplitude a of F = F0 (1 + a sin) for a peak-to-valley range of dm mag (dm < infinity gives a < 1)."""
    k = 10**(0.4 * np.asarray(dm, float))
    return (k - 1) / (k + 1)


def _two(ph):
    return 0.88 * np.cos(4 * np.pi * ph) + 0.12 * np.cos(2 * np.pi * ph + 0.6)


_g = _two(np.linspace(0, 1, 20001))
_LO, _HI = float(_g.min()), float(_g.max())                    # exact extremes, so that the full range equals dm


def shape(kind, ph, dm):
    """Relative flux (unnormalised) at phase ph in [0,1) for a full range of dm magnitudes; always positive."""
    ph = np.mod(ph, 1.0)
    k = 10**(-0.4 * np.asarray(dm, float))                     # faintest / brightest
    if kind == "sin":
        a = amp(dm)
        return 1 + a * np.sin(2 * np.pi * ph)
    if kind == "double":                                       # two unequal maxima and minima per repeat time
        return k + (1 - k) * np.clip((_two(ph) - _LO) / (_HI - _LO), 0, 1)
    if kind == "eclipse":                                      # flat with one V-shaped minimum lasting 15 % of the repeat time
        d = np.minimum(ph, 1 - ph)
        return 1 - (1 - k) * np.clip(1 - d / 0.075, 0, 1)
    raise ValueError(kind)


def relative_flux(kind, mids_h, exp_h, P, phase, dm, nsub=5):
    """Mean relative flux in each exposure. mids_h: exposure mid-times in hours."""
    s = (np.arange(nsub) + 0.5) / nsub - 0.5
    t = np.asarray(mids_h)[..., None] + s * exp_h
    if kind == "drop":                                         # single step to 10^(-0.4 dm) of the flux at time `phase` (h)
        return np.where(t < phase, 1.0, 10**(-0.4 * dm)).mean(-1)
    return shape(kind, t / P + phase, dm).mean(-1)
