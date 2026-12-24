"""Empirical effective PSF, varying smoothly over the focal plane, from isolated unsaturated field stars.

1. select   : compact, isolated, high S/N entries of WORK/sources; read 25x25 stamps from the strips
2. build    : Anderson & King style iteration. Each oversampled node is a quadratic polynomial of focal-plane position,
              fitted to all stars. A per-CCD solution was tried first and rejected: about 230 star images per CCD are too few.
3. test     : holdout stars (20 % of the sky cells): PSF/aperture flux ratio, chi2, dependence on date and focal-plane position
Output: WORK/psf/psf_quad.npz (144 PSFs), WORK/psf/stars.npz, results/psf_summary.json
"""
import argparse
import json
import os
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

from ees_psf import NG, OS, R, fit_star, psf_at, stamp
from s03_strips import load_strip

H = 12


def star_table(work, p):
    z = np.load(p, allow_pickle=False)
    t = z["tab"]
    C = {k: i for i, k in enumerate(z["cols"])}
    conc = t[:, C["f1"]] / t[:, C["f3"]]
    sn = t[:, C["f1"]] / t[:, C["e1"]]
    ax = t[:, C["b"]] / t[:, C["a"]]
    good = ((sn > 60) & (t[:, C["sat"]] < 9000) & (t[:, C["nbad3"]] == 0) & (t[:, C["nbad10"]] <= 6) & (t[:, C["flag"]] == 0)
            & (t[:, C["fr50"]] < 1.30) & (t[:, C["fr50"]] > 0.9) & (conc > 0.74) & (conc < 0.92) & (ax > 0.75))
    out = []
    for e in np.unique(t[:, 0]):
        q = np.where(t[:, 0] == e)[0]
        g = [i for i in q if good[i]]
        for i in g:
            d = np.hypot(t[q, C["x"]] - t[i, C["x"]], t[q, C["y"]] - t[i, C["y"]])
            nb = (d > 0.1) & (d < 14)
            if np.any(t[q, C["f3"]][nb] > 0.01 * t[i, C["f3"]]):
                continue
            out.append((str(z["keys"][int(e)]), i))
    return t, C, out


def select(args):
    work, p = args
    name = p.stem
    t, C, L = star_table(work, p)
    by = {}
    for k, i in L:
        by.setdefault(k, []).append(i)
    res = []
    for k, ii in by.items():
        m = load_strip(work / "strips" / name / f"{name}_{k}.strip")
        sci, y0 = m["sci"], m["y0"]
        for i in ii:
            x, y = t[i, C["x"]], t[i, C["y"]] - y0
            ix, iy = int(round(x)), int(round(y))
            if ix - H < 0 or iy - H < 0 or ix + H >= 2048 or iy + H >= sci.shape[0]:
                continue
            s = np.s_[iy - H:iy + H + 1, ix - H:ix + H + 1]
            bad = (m["flg"][s] & (1 | (1 << 30))) != 0
            v, d = k.split("_")
            sig2 = t[i, C["rmsbkg"]]**2
            res.append((sci[s] - t[i, C["bkg"]], bad, [m["quad"], int(v), int(d), ix, iy + y0, x - ix + H, y - (iy) + H, t[i, C["f3"]], sig2, t[i, C["ra"]], t[i, C["dec"]]]))
    return res


def focal(M, prim):
    """Focal-plane coordinates of each star in units of 0.4 deg, from the reconstructed pointing."""
    from ees_geom import to_plane
    out = np.zeros((len(M), 2))
    key = np.round(M[:, 1:3]).astype(int)
    for v, d in np.unique(key, axis=0):
        q = (key[:, 0] == v) & (key[:, 1] == d)
        ra, dec, pa = prim[(v, d)]
        x, y = to_plane(M[q, 9], M[q, 10], ra, dec)
        p = np.radians(pa)
        out[q] = np.column_stack([x * np.cos(p) - y * np.sin(p), x * np.sin(p) + y * np.cos(p)]) / 1440
    return out


def terms(X):
    x, y = X[:, 0], X[:, 1]
    return np.column_stack([np.ones(len(x)), x, y, x * x, x * y, y * y])


def psf_of(P, T):
    return np.tensordot(T, P, axes=(0, 0))


def fitall(args):
    P, S, B, M, T, xc, yc, f, rad = args
    yy, xx = np.mgrid[0:25, 0:25]
    base = np.zeros(S.shape)
    chi = np.zeros(len(S))
    ferr = np.zeros(len(S))
    for i in range(len(S)):
        g = psf_of(P, T[i])
        w = np.where(B[i], 0, 1 / (M[i, 8] + np.maximum(S[i], 0) / 3.48 + (0.01 * S[i])**2))
        w = np.where(np.hypot(xx - M[i, 5], yy - M[i, 6]) < rad, w, 0)
        ff, x_, y_, b_, c_, cv = fit_star(g, S[i].astype(float), w, xc[i], yc[i], f[i])
        if np.isfinite(c_) and np.hypot(x_ - M[i, 5], y_ - M[i, 6]) < 0.6 and ff > 0:
            xc[i], yc[i], f[i] = x_, y_, ff
            chi[i], ferr[i] = c_ / max(1, (w > 0).sum() - 4), cv[0, 0]**.5
        else:
            chi[i] = np.nan
        base[i] = stamp(g, xc[i], yc[i], 0, 0, 25, 25)
    return base, xc, yc, f, chi, ferr


def pmap(pool, P, S, B, M, T, xc, yc, f, rad):
    ch = np.array_split(np.arange(len(S)), 16)
    R_ = pool.map(fitall, [(P, S[c], B[c], M[c], T[c], xc[c], yc[c], f[c], rad) for c in ch])
    return [np.concatenate([r[k] for r in R_]) for k in range(6)]


def build(pool, S, B, M, T, nit=6, nconst=3):
    from scipy.ndimage import convolve
    yy, xx = np.mgrid[0:25, 0:25]
    xc, yc, f = M[:, 5].copy(), M[:, 6].copy(), M[:, 7].copy()
    nt = T.shape[1]
    P = np.zeros((nt, NG, NG))
    node = np.arange(NG) / OS - R
    rr = np.hypot(*np.meshgrid(node, node))
    base = np.zeros(S.shape)
    lim = R + 0.4
    k1 = np.array([-3, 12, 17, 12, -3]) / 35.0
    for it in range(nit):
        k = 1 if it < nconst else nt
        dx, dy = xx[None] - xc[:, None, None], yy[None] - yc[:, None, None]
        val = S / f[:, None, None]
        var = (M[:, 8][:, None, None] + np.maximum(S, 0) / 3.48) / f[:, None, None]**2 + (0.01 * np.abs(val))**2 + 1e-8
        ok = ~B & (np.abs(dx) < lim) & (np.abs(dy) < lim) & np.isfinite(S)
        si = np.broadcast_to(np.arange(len(S))[:, None, None], S.shape)[ok]
        r, w = (val - base)[ok], 1 / var[ok]
        idx = np.round((dy[ok] + R) * OS).astype(int) * NG + np.round((dx[ok] + R) * OS).astype(int)
        q = (np.round((dy[ok] + R) * OS) >= 0) & (np.round((dx[ok] + R) * OS) >= 0) & (np.round((dy[ok] + R) * OS) < NG) & (np.round((dx[ok] + R) * OS) < NG)
        r, w, idx, si = r[q], w[q], idx[q], si[q]
        tt = T[si, :k]
        keep = np.ones(len(r), bool)
        for _ in range(3):
            N = np.zeros((NG * NG, k, k))
            y = np.zeros((NG * NG, k))
            ww = np.where(keep, w, 0)
            for a in range(k):
                y[:, a] = np.bincount(idx, ww * r * tt[:, a], NG * NG)
                for b in range(a, k):
                    N[:, a, b] = N[:, b, a] = np.bincount(idx, ww * tt[:, a] * tt[:, b], NG * NG)
            N += np.eye(k)[None] * (1e-6 + 1e-3 * N[:, :1, :1])
            sol = np.linalg.solve(N, y[:, :, None])[:, :, 0]
            keep = np.abs(r - (sol[idx] * tt).sum(1)) * np.sqrt(w) < 4.5
        a = np.clip((rr - 3.5) / 1.5, 0, 1)
        for j in range(k):
            dg = sol[:, j].reshape(NG, NG)
            s1 = convolve(dg, np.outer(k1, k1), mode="nearest") if j == 0 else convolve(dg, np.full((3, 3), 1 / 9), mode="nearest")
            s2 = convolve(dg, np.full((5, 5), 1 / 25), mode="nearest")
            P[j] += s1 * (1 - a) + s2 * a
        # total of the constant term is 1, varying terms carry no flux
        P[0] /= P[0].sum() / OS**2
        for j in range(1, nt):
            P[j] -= P[0] * (P[j].sum() / OS**2)
        base, xc, yc, f, chi, _ = pmap(pool, P, S, B, M, T, xc, yc, f, 9.0)
        print("iter", it, "terms", k, "median chi2/dof", round(float(np.nanmedian(chi)), 3), flush=True)
    return P


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    (a.work / "psf").mkdir(exist_ok=True)
    sp = a.work / "psf" / "stars.npz"
    pool = Pool(a.procs)
    if not sp.exists():
        L = [r for x in pool.imap_unordered(select, [(a.work, p) for p in sorted((a.work / "sources").glob("P1-*.npz")) if ".part" not in p.name], chunksize=4) for r in x]
        S = np.array([r[0] for r in L], "f4")
        B = np.array([r[1] for r in L])
        M = np.array([r[2] for r in L], float)
        # one entry per (exposure, star): strips of neighbouring targets overlap
        key = np.round(M[:, [1, 2, 0, 3, 4]]).astype(int)
        _, u = np.unique(key, axis=0, return_index=True)
        S, B, M = S[u], B[u], M[u]
        np.savez_compressed(sp, S=S, B=B, M=M)
    z = np.load(sp)
    S, B, M = z["S"], z["B"], z["M"]
    prim, qpos = {}, {}
    for p in (a.work / "headers").glob("*.json"):
        r = json.loads(p.read_text())
        prim[(int(r["visit"]), r["dither"])] = [r["primary"][k] for k in ("RA", "DEC", "PA")]
        if not len(qpos):
            qm = np.zeros((144, 11))
            qm[:, 1], qm[:, 2] = int(r["visit"]), r["dither"]
            qm[:, 9] = [q["CRVAL1"] for q in r["quads"]]
            qm[:, 10] = [q["CRVAL2"] for q in r["quads"]]
            qpos = qm
    T = terms(focal(M, prim))
    Tq = terms(focal(qpos, prim))
    # holdout by sky cell so that one star is never in both sets
    hold = (np.floor(M[:, 9] * 3600 / 40).astype(int) * 7 + np.floor(M[:, 10] * 3600 / 40).astype(int) * 13) % 5 == 0
    print("star images", len(S), "holdout", int(hold.sum()), flush=True)
    P = build(pool, S[~hold], B[~hold], M[~hold], T[~hold])
    G = np.array([psf_of(P, t) for t in Tq])
    np.savez_compressed(a.work / "psf" / "psf_quad.npz", G=G, P=P, Tq=Tq)
    base, x, y, f, chi, ferr = pmap(pool, P, S, B, M, T, M[:, 5].copy(), M[:, 6].copy(), M[:, 7].copy(), 6.0)
    np.savez_compressed(a.work / "psf" / "starphot.npz", x=x, y=y, f=f, ferr=ferr, chi=chi, hold=hold, T=T)
    q = f / M[:, 7]
    med = lambda v: float(np.nanmedian(v))
    mad = lambda v: float(1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v))))
    day = np.array([prim[(int(m[1]), int(m[2]))][0] for m in M])
    vq = np.quantile(M[:, 1], np.linspace(0, 1, 6))
    js = dict(n_star_images=int(len(S)), n_holdout=int(hold.sum()),
              psf_over_ap10=dict(build=[med(q[~hold]), mad(q[~hold])], holdout=[med(q[hold]), mad(q[hold])]),
              chi2_dof=dict(build=med(chi[~hold]), holdout=med(chi[hold])),
              ratio_by_visit_quintile=[med(q[(M[:, 1] >= lo) & (M[:, 1] <= hi)]) for lo, hi in zip(vq[:-1], vq[1:])],
              ratio_by_ccd=[med(q[(M[:, 0] - 1) // 4 == c]) for c in range(36)],
              noise_area_px=[float(1 / np.sum(stamp(G[c], 12, 12, 0, 0, 25, 25)**2)) for c in range(144)],
              encircled_5x5=[float(np.sum(stamp(G[c], 12, 12, 0, 0, 25, 25)[10:15, 10:15])) for c in range(144)])
    json.dump(js, open(a.out / "psf_summary.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in js.items() if k not in ("noise_area_px", "encircled_5x5")}))
    print("noise area px", np.round(np.percentile(js["noise_area_px"], [0, 10, 50, 90, 100]), 2), "5x5", np.round(np.percentile(js["encircled_5x5"], [0, 50, 100]), 3))


if __name__ == "__main__":
    main()
