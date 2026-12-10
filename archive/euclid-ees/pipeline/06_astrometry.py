"""S6: astrometry of the stack catalogues against Gaia DR3.

1. Gaia DR3 sources over the subset footprint, propagated to each stack's
   effective epoch with proper motion and parallax ignored (parallax < 1 mas for
   almost all; Euclid's position adds < parallax).
2. Match within 0.3"; residuals for unsaturated point sources.
3. Fit a smooth correction per stack (3rd-order polynomial in mosaic x, y for
   dRA*cosDec and dDec) only if it reduces the scatter; store both.
4. Store corrected ra_c, dec_c in the catalogue.

usage: python3 euclid-ees/pipeline/06_astrometry.py [obs ...] [--per-obs]   (phase 1: --per-obs)
Output: work/gaia.npz, work/cat/OBS.npz (adds ra_c, dec_c), data/astrometry.json
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

from common import DATA, GAIA_TAP, WORK, load, log, save, stack_epoch_jd, tap

GAIA = os.path.join(WORK, "gaia.npz")          # phase 0: one query over the subset box
GAIA_DIR = os.path.join(WORK, "gaia")          # phase 1: one query per observation footprint
COLS = ("ra", "dec", "pmra", "pmdec", "parallax", "ra_error", "dec_error", "pmra_error", "pmdec_error",
        "phot_g_mean_mag", "ruwe")


def gaia_box(ra0, ra1, de0, de1):
    rows = tap("SELECT source_id, ra, dec, pmra, pmdec, parallax, ra_error, dec_error, pmra_error, pmdec_error, "
               "phot_g_mean_mag, ruwe, astrometric_params_solved FROM gaiadr3.gaia_source "
               f"WHERE ra BETWEEN {ra0} AND {ra1} AND dec BETWEEN {de0} AND {de1}", url=GAIA_TAP)
    f = lambda k: np.array([float(r[k]) if r[k] not in ("", None) else np.nan for r in rows])  # noqa: E731
    g = {k: f(k) for k in COLS}
    g["source_id"] = np.array([int(r["source_id"]) for r in rows], dtype=np.int64)
    return g


def gaia(obs_list):
    """Gaia DR3 over the footprint of the given observations. The phase-0 subset uses its single cached
    box (work/gaia.npz); any other observation gets its own cached box (work/gaia/OBS.npz)."""
    if len(obs_list) > 1:
        if os.path.exists(GAIA):
            return dict(np.load(GAIA))
        poly = np.vstack([np.array(f["poly"]) for o in obs_list for f in o["vis"]])
        g = gaia_box(poly[:, 0].min() - 0.02, poly[:, 0].max() + 0.02, poly[:, 1].min() - 0.02,
                     poly[:, 1].max() + 0.02)
        np.savez(GAIA, **g)
        return g
    o = obs_list[0]
    os.makedirs(GAIA_DIR, exist_ok=True)
    p = os.path.join(GAIA_DIR, o["id"] + ".npz")
    if os.path.exists(p):
        return dict(np.load(p))
    poly = np.vstack([np.array(f["poly"]) for f in o["vis"]])
    g = gaia_box(round(poly[:, 0].min() - 0.02, 4), round(poly[:, 0].max() + 0.02, 4),
                 round(poly[:, 1].min() - 0.02, 4), round(poly[:, 1].max() + 0.02, 4))
    if len(g["ra"]) < 200:
        raise RuntimeError(f"only {len(g['ra'])} Gaia sources for {o['id']}: query truncated or failed?")
    np.savez(p, **g)
    log(o["id"], "Gaia sources:", len(g["ra"]))
    return g


def propagate(g, jd):
    dt = (jd - 2457389.0) / 365.25          # Gaia DR3 epoch J2016.0
    pmra = np.nan_to_num(g["pmra"])
    pmde = np.nan_to_num(g["pmdec"])
    de = g["dec"] + pmde * dt / 3.6e6
    ra = g["ra"] + pmra * dt / 3.6e6 / np.cos(np.radians(g["dec"]))
    # position error at epoch (mas)
    e = np.sqrt(np.nan_to_num(g["ra_error"]) ** 2 + np.nan_to_num(g["dec_error"]) ** 2 +
                (np.nan_to_num(g["pmra_error"]) ** 2 + np.nan_to_num(g["pmdec_error"]) ** 2) * dt ** 2)
    return ra, de, e / np.sqrt(2)


def poly_terms(x, y, order=3):
    return np.column_stack([x ** i * y ** j for i in range(order + 1) for j in range(order + 1 - i)])


def robust_std(v):
    return float(1.4826 * np.median(np.abs(v - np.median(v))))


def main(argv):
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    sub = load("subset.json")["obs"]
    per_obs = "--per-obs" in argv
    argv = [a for a in argv if not a.startswith("--")]
    g = None if per_obs else gaia([inv[k] for k in sub])
    res = load("astrometry.json")["obs"] if os.path.exists(os.path.join(DATA, "astrometry.json")) else {}
    for oid in argv or sub:
        cp = os.path.join(WORK, "cat", oid + ".npz")
        if not os.path.exists(cp):
            continue
        if per_obs:
            g = gaia([inv[oid]])
        c = dict(np.load(cp))
        jd = stack_epoch_jd(inv[oid])
        gra, gde, gerr = propagate(g, jd)
        dec0 = np.radians(np.median(c["dec"]))
        A = np.column_stack([c["ra"] * np.cos(dec0), c["dec"]])
        B = np.column_stack([gra * np.cos(dec0), gde])
        d, j = cKDTree(B).query(A, distance_upper_bound=0.3 / 3600)
        m = np.isfinite(d)
        snr = c["flux"] / c["fluxerr"]
        good_g = (g["phot_g_mean_mag"] < 20.7) & (np.nan_to_num(g["ruwe"], nan=9) < 1.4) & np.isfinite(g["pmra"])
        sel = m.copy()
        sel[m] &= good_g[j[m]]
        sel &= (c["flag"] == 0) & (snr > 30) & (c["peak"] < 30) & (c["fr"] < 1.4) & (c["wrel"] > 0.6)
        i, k = np.where(sel)[0], j[sel]
        dra = (c["ra"][i] - gra[k]) * np.cos(np.radians(gde[k])) * 3.6e6     # mas
        dde = (c["dec"][i] - gde[k]) * 3.6e6
        gmag = g["phot_g_mean_mag"][k]
        # clip
        ok = (np.abs(dra - np.median(dra)) < 5 * robust_std(dra)) & (np.abs(dde - np.median(dde)) < 5 * robust_std(dde))
        x = (c["x"][i] - 13000) / 13000
        y = (c["y"][i] - 15700) / 15700
        T = poly_terms(x, y)
        cra, *_ = np.linalg.lstsq(T[ok], dra[ok], rcond=None)
        cde, *_ = np.linalg.lstsq(T[ok], dde[ok], rcond=None)
        rra, rde = dra - T @ cra, dde - T @ cde
        # half-sample cross-validation, to keep the fit only if it really helps
        h = np.arange(ok.sum()) % 2 == 0
        Tk, ra_k, de_k = T[ok], dra[ok], dde[ok]
        ca, *_ = np.linalg.lstsq(Tk[h], ra_k[h], rcond=None)
        cd, *_ = np.linalg.lstsq(Tk[h], de_k[h], rcond=None)
        cv = np.hypot(robust_std(ra_k[~h] - Tk[~h] @ ca), robust_std(de_k[~h] - Tk[~h] @ cd))
        raw = np.hypot(robust_std(ra_k[~h] - np.median(ra_k)), robust_std(de_k[~h] - np.median(de_k)))
        use = cv < 0.95 * raw
        bins = [(17, 19), (19, 20), (20, 20.7)]
        stats = dict(
            epoch_jd=jd, n_match=int(m.sum()), n_used=int(ok.sum()),
            median_offset_mas=[round(float(np.median(dra[ok])), 2), round(float(np.median(dde[ok])), 2)],
            rms_raw_mas=[round(robust_std(dra[ok]), 2), round(robust_std(dde[ok]), 2)],
            rms_fit_mas=[round(robust_std(rra[ok]), 2), round(robust_std(rde[ok]), 2)],
            cv_total_raw=round(raw, 2), cv_total_fit=round(cv, 2), correction_applied=bool(use),
            by_G={f"{a}-{b}": dict(n=int(((gmag >= a) & (gmag < b) & ok).sum()),
                                   rms_mas=round(float(np.hypot(
                                       robust_std((rra if use else dra)[ok & (gmag >= a) & (gmag < b)]),
                                       robust_std((rde if use else dde)[ok & (gmag >= a) & (gmag < b)])) / np.sqrt(2)), 2),
                                   gaia_err_mas=round(float(np.median(gerr[k][ok & (gmag >= a) & (gmag < b)])), 2))
                  for a, b in bins})
        xa = (c["x"] - 13000) / 13000
        ya = (c["y"] - 15700) / 15700
        Ta = poly_terms(xa, ya)
        if use:
            c["ra_c"] = c["ra"] - (Ta @ cra) / 3.6e6 / np.cos(np.radians(c["dec"]))
            c["dec_c"] = c["dec"] - (Ta @ cde) / 3.6e6
        else:
            off_ra, off_de = np.median(dra[ok]), np.median(dde[ok])
            c["ra_c"] = c["ra"] - off_ra / 3.6e6 / np.cos(np.radians(c["dec"]))
            c["dec_c"] = c["dec"] - off_de / 3.6e6
        c["epoch_jd"] = np.full(1, jd)
        np.savez_compressed(cp, **c)
        res[oid] = stats
        log(oid, stats)
    save("astrometry.json", dict(note="residuals vs Gaia DR3 propagated to stack epoch; mas; robust std "
                                      "(1.4826 MAD); by_G rms is per coordinate",
                                 obs=res))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
