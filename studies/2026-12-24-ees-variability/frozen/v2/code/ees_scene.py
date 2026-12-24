"""Forced photometry of a moving point source with a marginalised static scene, on native pixels.

For every visit of a track the pixels of all exposures covering that patch of sky are modelled as
    d_e(x) = f_e * PSF_e(x - x_target,e ; trailed)  +  sum_g s_g PSF_e(x - x_g)  +  b_e  +  noise .
s_g is a static point-source grid (zero-mean Gaussian prior), b_e a local background with a tight prior from a box.

1. prepare(): the exposures of the OTHER visits give a Gaussian posterior (mean, covariance) of s_g at each visit's patch.
   Where a slow target still overlaps its own patch in another visit, its flux there is a free nuisance parameter.
2. photometer(): the exposures of the visit itself are solved by generalised least squares with that posterior as the
   prior of the scene. f_e is free, has a flat prior and may be negative. The covariance contains pixel noise, source
   noise at the track-mean flux, background error and the shared template error.
Fluxes are in ADU of the exposure until scaled with FLXSCALE (microJy per ADU) and the relative zero point.
"""
import json
from pathlib import Path

import numpy as np
from numba import njit
from scipy.linalg import cho_factor, cho_solve

from ees_geom import D2R, QuadWCS, T_OFF_S
from ees_psf import eval_points, psf_at
from s03_strips import load_strip

FL_BAD = 1 | (1 << 30)
FL_CRREG, FL_STAR, FL_STITCH, FL_EDGE = 512, 1 << 18, 1 << 23, 1 << 6
FL_OBJ = 1 << 24


@njit(cache=True, fastmath=True)
def scene_design(g, px, py, gx, gy, rmax2):
    A = np.zeros((len(px), len(gx)))
    for i in range(len(px)):
        for j in range(len(gx)):
            dx, dy = px[i] - gx[j], py[i] - gy[j]
            if dx * dx + dy * dy < rmax2:
                A[i, j] = psf_at(g, dx, dy)
    return A


class Exposure:
    __slots__ = "key visit dither quad y0 sci bad flg rms wcs scale gain mid exptime psf shift ny cosmic crreg med".split()


class TargetData:
    """All strips of one target with calibration attached."""

    def __init__(self, work, name, rows, psf, zp=None, shifts=None):
        self.name = name
        self.exps = []
        self.psf = psf
        for r in rows:
            p = Path(work) / "strips" / name / f"{name}_{r['visit']}_{r['dither']}.strip"
            if not p.exists():
                continue
            m = load_strip(p)
            H = json.loads((Path(work) / "headers" / f"{r['visit']}_{r['dither']}.json").read_text())
            h = H["quads"][m["quad"] - 1]
            e = Exposure()
            e.key, e.visit, e.dither, e.quad, e.y0 = f"{r['visit']}_{r['dither']}", r["visit"], int(r["dither"]), m["quad"], m["y0"]
            e.sci, e.rms, e.flg = m["sci"], m["rms"], m["flg"]
            e.bad = (e.flg & FL_BAD) != 0
            e.wcs = QuadWCS(h)
            z = 1.0 if zp is None else zp.get((e.visit, e.dither, (e.quad - 1) // 4), 1.0)
            e.scale = float(h["FLXSCALE"]) * z
            e.gain = float(h["GAIN"])
            e.exptime = float(h["EXPTIME"])
            e.mid = float(h["MJD-OBS"]) + (e.exptime / 2 + T_OFF_S) / 86400
            e.psf = psf[e.quad - 1]
            e.shift = (0.0, 0.0) if shifts is None else shifts.get(e.key, (0.0, 0.0))     # arcsec added to header sky positions
            e.ny = e.sci.shape[0]
            e.cosmic = float(h.get("COSMICPC", 0))
            e.crreg = bool((e.flg & FL_CRREG).any())
            self.exps.append(e)
        self.exps.sort(key=lambda e: e.mid)

    def sky2pix(self, e, ra, dec):
        """Strip pixel coordinates of a sky position, with the exposure registration applied."""
        x, y = e.wcs.sky2pix(np.asarray(ra) - e.shift[0] / 3600 / np.cos(np.asarray(dec) * D2R), np.asarray(dec) - e.shift[1] / 3600)
        return x, y - e.y0


def local_sky(e, x, y, half=25, hole=7.0):
    x0, x1 = max(0, int(x) - half), min(2048, int(x) + half + 1)
    y0, y1 = max(0, int(y) - half), min(e.ny, int(y) + half + 1)
    if x1 - x0 < 10 or y1 - y0 < 10:
        return np.nan, np.nan, 0
    s = np.s_[y0:y1, x0:x1]
    im, fl = e.sci[s], e.flg[s]
    yy, xx = np.mgrid[y0:y1, x0:x1]
    ok = ~e.bad[s] & ((fl & FL_OBJ) == 0) & (np.hypot(xx - x, yy - y) > hole)
    if ok.sum() < 150:
        ok = ~e.bad[s] & (np.hypot(xx - x, yy - y) > hole)
        if ok.sum() < 150:
            return np.nan, np.nan, 0
    v = im[ok]
    r = float(np.median(e.rms[s][ok]))
    m = float(np.median(v))
    for _ in range(4):
        q = np.abs(v - m) < 2.5 * r
        if q.sum() < 80:
            return np.nan, np.nan, 0
        m = float(v[q].mean())
    return m, r, int(q.sum())


DEF = dict(r_data=5.0, r_pad=2.0, spacing=0.8, r_psf=6.5, tau0=1.0, adapt=1.0, sig_b=0.15, info_min=0.6, clip=5.0, model_err=0.03,
           use_scene=True, edge=8.0, far_px=10.0, nsub=5, reprepare_px=1.0)


def predict_pixels(td, track, cfg=DEF):
    """Per exposure: strip pixel position, trail vector over the exposure, edge distance, sky position."""
    out = []
    for e in td.exps:
        ra, dec, (ve, vn) = track(e.mid)
        x, y = td.sky2pix(e, ra, dec)
        h = e.exptime / 3600
        x2, y2 = td.sky2pix(e, ra + ve * h / 3600 / np.cos(dec * D2R), dec + vn * h / 3600)
        ed = min(x, y, 2047 - x, e.ny - 1 - y)
        out.append((float(x), float(y), float(x2 - x), float(y2 - y), float(ed), float(ra), float(dec)))
    return out


def _disk(e, cen, R):
    """Pixels within R of any of the centres (2 x k array), clipped to the strip."""
    xl, xh = max(0, int(np.floor(cen[0].min() - R))), min(2047, int(np.ceil(cen[0].max() + R)))
    yl, yh = max(0, int(np.floor(cen[1].min() - R))), min(e.ny - 1, int(np.ceil(cen[1].max() + R)))
    if xh <= xl or yh <= yl:
        return None
    yy, xx = np.mgrid[yl:yh + 1, xl:xh + 1]
    yy, xx = yy.ravel(), xx.ravel()
    d = np.min(np.hypot(xx[:, None] - cen[0][None], yy[:, None] - cen[1][None]), axis=1)
    return xx[d < R], yy[d < R]


def _data(e, xx, yy, img_i):
    d = e.sci[yy, xx].astype(float)
    if img_i is not None:
        sl, im = img_i
        j0, i0 = sl[0].start, sl[1].start
        q = (yy >= j0) & (yy < sl[0].stop) & (xx >= i0) & (xx < sl[1].stop)
        d[q] += im[yy[q] - j0, xx[q] - i0]
    return d


class Patch:
    __slots__ = "visit own J0 gx gy mu Sig ntemp near tp Nfar rfar tau2 nb".split()


def prepare(td, P, cfg, img=None):
    """Static-scene posterior for each visit patch, from the exposures of the other visits only."""
    c, ex = cfg, td.exps
    inside = [p[4] >= c["edge"] for p in P]
    vis = list(dict.fromkeys(e.visit for i, e in enumerate(ex) if inside[i]))
    out = []
    for v in vis:
        own = [i for i, e in enumerate(ex) if e.visit == v and inside[i]]
        ra0, de0 = np.mean([P[i][5] for i in own]), np.mean([P[i][6] for i in own])
        cd = np.cos(de0 * D2R)
        tp = np.array([[(P[i][5] - ra0) * cd * 36000, (P[i][6] - de0) * 36000] for i in own])       # 0.1 arcsec units
        p = Patch()
        p.visit, p.own, p.tp, p.near = v, own, tp, []
        R, ext, sp = c["r_data"], c["r_data"] + c["r_pad"], c["spacing"]
        lo, hi = tp.min(0) - ext, tp.max(0) + ext
        gx, gy = np.meshgrid(np.arange(lo[0], hi[0] + sp, sp), np.arange(lo[1], hi[1] + sp, sp))
        gx, gy = gx.ravel(), gy.ravel()
        d = np.min(np.hypot(gx[:, None] - tp[None, :, 0], gy[:, None] - tp[None, :, 1]), axis=1)
        p.gx, p.gy = gx[d < ext], gy[d < ext]
        ns = len(p.gx)
        geo = {}
        for i, e in enumerate(ex):
            a = td.sky2pix(e, np.array([ra0, ra0 + 1 / cd / 36000, ra0]), np.array([de0, de0, de0 + 1 / 36000]))
            geo[i] = (np.array([a[0][0], a[1][0]]), np.array([[a[0][1] - a[0][0], a[0][2] - a[0][0]], [a[1][1] - a[1][0], a[1][2] - a[1][0]]]))
        p.J0 = geo
        p.ntemp = 0
        p.mu, p.Sig, p.Nfar, p.rfar, p.tau2, p.nb = np.zeros(ns), None, None, None, None, []
        if c["use_scene"]:
            B, xx_of = [], {}
            for i, e in enumerate(ex):
                if e.visit == v:
                    continue
                X0, J = geo[i]
                cen = X0[:, None] + J @ tp.T
                if cen[0].min() < 3 or cen[0].max() > 2044 or cen[1].min() < 0 or cen[1].max() > e.ny - 1:
                    continue
                q = _disk(e, cen, R)
                if q is None:
                    continue
                xx, yy = q
                m, r, ng = local_sky(e, float(cen[0].mean()), float(cen[1].mean()))
                if not np.isfinite(m):
                    continue
                pg = X0[:, None] + J @ np.array([p.gx, p.gy])
                S = scene_design(e.psf, xx.astype(float), yy.astype(float), pg[0], pg[1], c["r_psf"]**2)
                t = None
                if P[i][4] > -3 and np.min(np.hypot(P[i][0] - cen[0], P[i][1] - cen[1])) < c["far_px"]:
                    t = eval_points(e.psf, xx.astype(float), yy.astype(float), P[i][0], P[i][1], P[i][2], P[i][3], c["nsub"])
                    p.near.append(i)
                B.append([i, e, _data(e, xx, yy, None if img is None else img.get(i)) - m, ~e.bad[yy, xx], S, t, r, ng])
                xx_of[i] = (xx, yy, m)
            p.ntemp = len(B)
            tau2 = np.full(ns, c["tau0"]**2)
            keep = [np.ones(len(b[2]), bool) for b in B]
            K = _smooth_kernel(p.gx, p.gy)
            mu = np.zeros(ns)
            for it in range(3 if B else 0):
                Nf, rf = np.diag(1 / tau2), np.zeros(ns)
                N, rhs, p.nb = np.zeros((ns, ns)), np.zeros(ns), []
                for near in (False, True):                        # exposures free of the target first; stacked for speed
                    Q, H, r1 = [], [], np.zeros(ns)
                    for b, kp in zip(B, keep):
                        i, e, d, good, S, t, r, ng = b
                        if (t is not None) != near:
                            continue
                        w = np.where(good & kp, 1 / (r**2 + np.maximum(S @ mu, 0) / e.gain + (c["model_err"] * (S @ mu))**2), 0.0)
                        U = np.column_stack([np.ones(len(d))] + ([t] if near else []))
                        pr = [1 / (c["sig_b"]**2 + r**2 / max(ng, 1))] + ([1e-8] if near else [])
                        G = (U * w[:, None]).T @ S
                        M = np.linalg.inv(U.T @ (U * w[:, None]) + np.diag(pr))
                        Q.append(S * np.sqrt(w)[:, None])
                        H.append(np.linalg.cholesky(M).T @ G)
                        r1 += (w * d) @ S - G.T @ (M @ (U.T @ (w * d)))
                        if near:
                            p.nb.append((i, xx_of[i], w, S, None, pr, r))
                    if Q:
                        Q, H = np.concatenate(Q), np.concatenate(H)
                        T_ = Q.T @ Q - H.T @ H
                        if near:
                            N, rhs = T_, r1
                        else:
                            Nf, rf = Nf + T_, r1
                N, rhs = Nf + N, rf + rhs
                p.Nfar, p.rfar, p.tau2 = Nf, rf, tau2
                cf = cho_factor(N, lower=True, check_finite=False)
                mu = cho_solve(cf, rhs, check_finite=False)
                if it < 2:
                    tau2 = c["tau0"]**2 + c["adapt"] * (K @ (np.maximum(K @ mu, 0)**2))
                    for k, b in enumerate(B):
                        i, e, d, good, S, t, r, ng = b
                        res = d - S @ mu
                        if t is not None:                                # remove the best target flux before clipping
                            g = good & keep[k]
                            res = res - t * ((t[g] @ res[g]) / max(t[g] @ t[g], 1e-9))
                        keep[k] = np.abs(res) < c["clip"] * np.sqrt(r**2 + np.maximum(S @ mu, 0) / e.gain + (c["model_err"] * (S @ mu))**2)
            if B:
                p.mu, p.Sig = mu, cho_solve(cf, np.eye(ns), check_finite=False)
            else:
                p.Sig = np.diag(tau2)
        out.append(p)
    return out


def refresh(td, P, patches, cfg, img):
    """Patches for an injection on a prepared track: only exposures in which the source overlaps its own template change."""
    out = []
    for p in patches:
        if not p.nb:
            out.append(p)
            continue
        import copy
        q = copy.copy(p)
        N, rhs = p.Nfar.copy(), p.rfar.copy()
        for i, (xx, yy, m), w, S, _, pr, r in p.nb:
            e = td.exps[i]
            d = _data(e, xx, yy, None if img is None else img.get(i)) - m
            t = eval_points(e.psf, xx.astype(float), yy.astype(float), P[i][0], P[i][1], P[i][2], P[i][3], cfg["nsub"])
            U = np.column_stack([np.ones(len(d)), t])
            Sw = S * w[:, None]
            G = U.T @ Sw
            M = np.linalg.inv(U.T @ (U * w[:, None]) + np.diag(pr))
            N += S.T @ Sw - G.T @ M @ G
            rhs += Sw.T @ d - G.T @ (M @ (U.T @ (w * d)))
        cf = cho_factor(N, lower=True, check_finite=False)
        q.mu, q.Sig = cho_solve(cf, rhs, check_finite=False), cho_solve(cf, np.eye(len(rhs)), check_finite=False)
        out.append(q)
    return out


def photometer(td, P, patches, cfg, img=None, detail=False):
    """Exposure fluxes and covariance (microJy) for the pixel positions P, given prepared patches."""
    c, ex = cfg, td.exps
    n = len(ex)
    st = np.array(["outside" if p[4] < 0 else ("edge" if p[4] < c["edge"] else "no_patch") for p in P], dtype="U16")
    A = {k: np.full(n, np.nan) for k in ("flux", "var", "chi", "stat", "estat", "sky", "skyrms", "maxres")}
    A["info"] = np.zeros(n)
    cov = np.zeros((n, n))
    I = {k: np.zeros(n, int) for k in ("flags", "nmask", "ntemp", "near")}
    blocks = []
    for p in patches:
        for i in p.own:
            e = ex[i]
            if P[i][4] < c["edge"]:
                continue
            cen = np.array([[P[i][0]], [P[i][1]]])
            xx, yy = _disk(e, cen, c["r_data"])
            m, r, ng = local_sky(e, P[i][0], P[i][1])
            if not np.isfinite(m):
                st[i] = "no_background"
                continue
            fx, fy = xx.astype(float), yy.astype(float)
            t = eval_points(e.psf, fx, fy, P[i][0], P[i][1], P[i][2], P[i][3], c["nsub"])
            good = ~e.bad[yy, xx]
            rad = np.hypot(xx - P[i][0], yy - P[i][1])
            A["sky"][i], A["skyrms"][i] = m, r
            I["flags"][i] = int(np.bitwise_or.reduce(e.flg[yy, xx][rad < 2.0])) & 0x7fffffff
            I["nmask"][i] = int((~good & (rad < 2.0)).sum())
            I["ntemp"][i], I["near"][i] = p.ntemp, len(p.near)
            A["info"][i] = (t[good]**2).sum() / max((t**2).sum(), 1e-12)
            if A["info"][i] < c["info_min"]:
                st[i] = "masked_core"
                continue
            d = _data(e, xx, yy, None if img is None else img.get(i)) - m
            if c["use_scene"]:
                X0, J = p.J0[i]
                pg = X0[:, None] + J @ np.array([p.gx, p.gy])
                S = scene_design(e.psf, fx, fy, pg[0], pg[1], c["r_psf"]**2)
                tm = S @ p.mu
            else:
                S, tm = None, np.zeros(len(d))
            st[i] = "ok"
            blocks.append(dict(i=i, p=p, e=e, d=d, t=t, S=S, tm=tm, good=good, rad=rad, r=r, ng=ng, keep=np.ones(len(d), bool), xx=xx, yy=yy))
    fb = 0.0
    for it in range(3):                    # 0: no source noise; 1: source noise at the track mean, clip; 2: final
        for p in patches:
            L = [b for b in blocks if b["p"] is p and st[b["i"]] == "ok"]
            if it == 2:
                for b in list(L):
                    t2 = b["t"]**2
                    A["info"][b["i"]] = t2[b["good"] & b["keep"]].sum() / t2.sum()
                    if A["info"][b["i"]] < c["info_min"]:
                        st[b["i"]] = "clipped_core"
                        A["flux"][b["i"]] = A["var"][b["i"]] = np.nan
                        L.remove(b)
            if not L:
                continue
            u = [b["good"] & b["keep"] for b in L]
            sz = [int(q.sum()) for q in u]
            of = np.concatenate([[0], np.cumsum(sz)])
            D = np.concatenate([(b["d"] - b["tm"])[q] for b, q in zip(L, u)])
            T = np.zeros((of[-1], len(L)))
            Kc = np.zeros((of[-1], of[-1]))
            if c["use_scene"]:
                SS = np.concatenate([b["S"][q] for b, q in zip(L, u)])
                Kc += SS @ p.Sig @ SS.T
            V = np.zeros(of[-1])
            for k, (b, q) in enumerate(zip(L, u)):
                s = slice(of[k], of[k + 1])
                T[s, k] = b["t"][q]
                mod = np.maximum(b["t"][q], 0) * fb / b["e"].scale + np.maximum(b["tm"][q], 0)
                V[s] = b["r"]**2 + mod / b["e"].gain + (c["model_err"] * mod)**2
                Kc[s, s] += c["sig_b"]**2 + b["r"]**2 / max(b["ng"], 1)
            Kc[np.arange(of[-1]), np.arange(of[-1])] += V
            cf = cho_factor(Kc, lower=True, check_finite=False)
            KT = cho_solve(cf, T, check_finite=False)
            Cf = np.linalg.inv(T.T @ KT)
            f = Cf @ (KT.T @ D)
            sc = np.array([b["e"].scale for b in L])
            for k, b in enumerate(L):
                i = b["i"]
                A["flux"][i] = f[k] * sc[k]
                A["var"][i] = Cf[k, k] * sc[k]**2
                for k2, b2 in enumerate(L):
                    cov[i, b2["i"]] = Cf[k, k2] * sc[k] * sc[k2]
                mod = np.maximum(b["t"], 0) * fb / sc[k] + np.maximum(b["tm"], 0)
                sv = b["r"]**2 + mod / b["e"].gain + (c["model_err"] * mod)**2
                if c["use_scene"]:
                    SP = b["S"] @ p.Sig
                    sv = sv + (SP * b["S"]).sum(1)
                res = b["d"] - b["tm"] - b["t"] * f[k]
                if it == 1:
                    b["keep"] = np.abs(res) < c["clip"] * np.sqrt(sv)
                if it == 2:
                    q = b["good"] & b["keep"] & (b["rad"] < 3.5)
                    A["chi"][i] = float((res[q]**2 / sv[q]).mean()) if q.any() else np.nan
                    q = b["good"] & (b["rad"] < 3.5)
                    A["maxres"][i] = float((np.abs(res[q]) / np.sqrt(sv[q])).max()) if q.any() else np.nan
                    if c["use_scene"]:
                        tw = b["t"] / (b["t"]**2).sum()
                        A["stat"][i] = float(tw @ b["tm"]) * sc[k]
                        A["estat"][i] = float((tw @ SP) @ (b["S"].T @ tw))**0.5 * sc[k]
                    if detail:
                        b["res"], b["f"] = res, f[k]
        ok = st == "ok"
        if it < 2 and ok.any():
            w = 1 / A["var"][ok]
            fb = max(0.0, float((A["flux"][ok] * w).sum() / w.sum()))
    bad = st != "ok"
    cov[bad] = 0
    cov[:, bad] = 0
    out = dict(keys=[e.key for e in ex], visit=[e.visit for e in ex], mid=np.array([e.mid for e in ex]), status=st, cov=cov, fbar=fb, **A, **I,
               x=np.array([p[0] for p in P]), y=np.array([p[1] + e.y0 for p, e in zip(P, ex)]), quad=np.array([e.quad for e in ex]), scale=np.array([e.scale for e in ex]))
    if detail:
        out["blocks"] = blocks
    return out


def measure(td, track, cfg=None, img=None, prep=None, detail=False):
    """Full measurement of one track. `prep` = (P0, patches) from an earlier call on (nearly) the same track is reused
    if every position moved by less than reprepare_px."""
    c = dict(DEF)
    if cfg:
        c.update(cfg)
    P = predict_pixels(td, track, c)
    if prep is not None:
        P0, patches = prep
        mv = max((np.hypot(a[0] - b[0], a[1] - b[1]) for a, b in zip(P, P0) if a[4] > -20), default=0)
        same = all((a[4] >= c["edge"]) == (b[4] >= c["edge"]) for a, b in zip(P, P0))
        if mv > c["reprepare_px"] or not same:
            prep = None
        else:
            patches = refresh(td, P, patches, c, img)
    if prep is None:
        patches = prepare(td, P, c, img)
        prep = (P, patches)
    m = photometer(td, P, patches, c, img, detail)
    m["prep"] = prep
    return m


def _smooth_kernel(gx, gy, s=0.9):
    d2 = (gx[:, None] - gx[None])**2 + (gy[:, None] - gy[None])**2
    K = np.exp(-0.5 * d2 / s**2)
    K[d2 > 9 * s * s] = 0
    return K / K.sum(1, keepdims=True)


def visits_of(m):
    """Combine exposures to visits by GLS. Returns dict of arrays (visit, t, f, C, n)."""
    ok = np.where(m["status"] == "ok")[0]
    vs = list(dict.fromkeys(np.array(m["visit"])[ok]))
    A = np.zeros((len(ok), len(vs)))
    for j, i in enumerate(ok):
        A[j, vs.index(m["visit"][i])] = 1
    if not len(ok):
        return dict(visit=[], t=np.zeros(0), f=np.zeros(0), C=np.zeros((0, 0)), n=np.zeros(0, int), chi_in=np.zeros(0))
    Ci = np.linalg.inv(m["cov"][np.ix_(ok, ok)])
    C = np.linalg.inv(A.T @ Ci @ A)
    W = C @ A.T @ Ci
    f = W @ m["flux"][ok]
    r = m["flux"][ok] - A @ f
    t = np.array([(W[j] * m["mid"][ok]).sum() for j in range(len(vs))])
    ch = np.array([r[A[:, j] > 0] @ np.linalg.inv(m["cov"][np.ix_(ok[A[:, j] > 0], ok[A[:, j] > 0])]) @ r[A[:, j] > 0] for j in range(len(vs))])
    return dict(visit=vs, t=t, f=f, C=C, n=A.sum(0).astype(int), chi_in=ch)
