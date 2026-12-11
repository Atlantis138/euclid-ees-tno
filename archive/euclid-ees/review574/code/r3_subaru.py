"""R3-Subaru (zero-trust review of P1-574): blind LOV scan of the HSCLA r2 warps of 2020-10-14..17, with an orbit that
uses NO Subaru position (2023 ours + our 2017 CFHT measurements; results/r3_subaru_pred.json). Criteria H1-H3 in
R3_PROTOCOL.md (committed before this ran).

usage: python3 r3_subaru.py [NBLANK]
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r2_orbit as R    # noqa: E402
import r3_des as D      # noqa: E402

PR = json.load(open(os.path.join(D.RES, "r3_subaru_pred.json")))
BADBITS = sum(1 << b for b in (0, 1, 2, 3, 4, 7, 8, 10, 12))
S_MAX = 4.0
SEED = 20261218


class Warp:
    def __init__(self, w):
        import sep
        from astropy.io import fits
        from astropy.wcs import WCS
        h = fits.open(w["file"])
        img = np.ascontiguousarray(h[1].data.astype(np.float32))
        msk = h[2].data
        bad = ((msk & BADBITS) != 0) | ~np.isfinite(img)
        img[bad] = 0
        bkg = sep.Background(img, mask=bad | ((msk & (1 << 5)) != 0), bw=48, bh=48)
        self.img = (img - bkg.back()) * 10 ** (-0.4 * (2.5 * np.log10(float(h[0].header["FLUXMAG0"])) - 30))
        self.rms = float(bkg.globalrms) * 10 ** (-0.4 * (2.5 * np.log10(float(h[0].header["FLUXMAG0"])) - 30))
        self.bad = bad
        self.w = WCS(h[1].header)
        self.ny, self.nx = img.shape
        pix = abs(h[1].header["CD1_1"]) * 3600
        fw = w.get("seeing") or 0.75
        self.fwhm_px = float(fw) / pix
        self.night = w["utc"][:10]
        self.visit = w["visit"]
        self.tile = w["tile"]
        self.tmpl = None
        self.tmpl_rms = None

    def phot(self, ra, dec, img=None, rms=None):
        img = self.img if img is None else img
        rms = self.rms if rms is None else rms
        x, y = self.w.all_world2pix(np.asarray(ra), np.asarray(dec), 0)
        H = int(np.ceil(1.6 * self.fwhm_px))
        sg = self.fwhm_px / 2.355
        f = np.full(len(x), np.nan); e = np.full(len(x), np.nan)
        ok = (x > H + 1) & (x < self.nx - H - 2) & (y > H + 1) & (y < self.ny - H - 2) & np.isfinite(x)
        if not ok.any():
            return f, e
        xi = np.round(x[ok]).astype(int); yi = np.round(y[ok]).astype(int)
        oy, ox = np.mgrid[-H:H + 1, -H:H + 1]
        X = xi[:, None, None] + ox; Y = yi[:, None, None] + oy
        dx = X - x[ok][:, None, None]; dy = Y - y[ok][:, None, None]
        P = np.exp(-(dx ** 2 + dy ** 2) / (2 * sg * sg))
        B = self.bad[Y, X]
        near = (B & (np.hypot(dx, dy) < self.fwhm_px)).any(axis=(1, 2))
        P = np.where(B, 0, P)
        s2 = (P * P).sum(axis=(1, 2))
        ff = (P * img[Y, X]).sum(axis=(1, 2)) / s2
        ee = rms / np.sqrt(s2)
        ff[near] = np.nan
        f[ok] = ff; e[ok] = ee
        return f, e


def lov_tracks():
    """Linear LOV of the no-Subaru orbit: positions [n_s, n_time]."""
    x = np.array(PR["state"]); cov = np.array(PR["cov"])
    lam, V = np.linalg.eigh(cov)
    # direction that dominates the 2020 sky uncertainty: take the top eigenvector (checked below by the sky spread)
    v = V[:, -1] * np.sqrt(lam[-1])
    utcs = sorted(PR["pred"])
    q = [dict(tdb=R.tdb(u)) for u in utcs]
    O = R.vectors("0", R.SITE["subaru"], [o["tdb"] for o in q])
    for o, r in zip(q, O):
        o["obs_xyz"] = (-r[:3]).tolist()
    nodes = np.arange(-S_MAX - 0.5, S_MAX + 0.51, 0.25)
    t0 = json.load(open(os.path.join(D.RES, "r3_lov.json")))["t0"]
    ra = np.zeros((len(nodes), len(q))); de = np.zeros_like(ra)
    for k, s in enumerate(nodes):
        ra[k], de[k], _ = R.predict(x + s * v, t0, q)
    R.save_cache()
    return nodes, utcs, ra, de


def main():
    nblank = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    from scipy.interpolate import CubicSpline
    nodes, utcs, ra, de = lov_tracks()
    scale = np.max(np.hypot(np.diff(ra, axis=0) * np.cos(np.radians(de[:-1])), np.diff(de, axis=0)) * 3600 / 0.25)
    sf = np.arange(-S_MAX, S_MAX + 1e-9, 0.06 / scale)
    RA = CubicSpline(nodes, ra, axis=0)(sf); DE = CubicSpline(nodes, de, axis=0)(sf)
    col = {u: i for i, u in enumerate(utcs)}
    warps = [w for w in PR["warps"] if w["filt"].startswith("r")]
    W = []
    for w in warps:
        try:
            W.append((col[w["utc"]], Warp(w)))
        except Exception as ex:      # noqa: BLE001
            print("warp fail", w["file"], ex)
    print("warps", len(W), "arcsec/sigma", round(scale, 2), "grid", len(sf), flush=True)
    for tile in sorted({w.tile for _, w in W}):
        ws = [w for _, w in W if w.tile == tile]
        for n in sorted({w.night for w in ws}):
            oth = [w for w in ws if w.night != n]
            if len(oth) < 2:
                continue
            cube = np.array([np.where(w.bad, np.nan, w.img) for w in oth])
            with np.errstate(all="ignore"):
                T = np.nanmedian(cube, 0).astype(np.float32)
                cnt = np.sum(np.isfinite(cube), 0)
            del cube
            trms = float(np.median([w.rms for w in oth])) * np.sqrt(np.pi / 2 / max(np.median(cnt), 1))
            T = np.where(cnt >= 2, T, np.nan)
            for w in ws:
                if w.night == n:
                    w.tmpl = T; w.tmpl_rms = trms
        print("templates", tile, flush=True)
    cd = np.cos(np.radians(DE))
    veto = D.LSVeto(np.concatenate([RA + a * 45 / 3600 / cd for a in (-1, 0, 1)]),
                    np.concatenate([DE + b * 45 / 3600 for b in (-1, 0, 1)]))
    nights = sorted({w.night for _, w in W})

    def curve(shift):
        ra_ = RA + shift[0] / 3600 / cd; de_ = DE + shift[1] / 3600
        vcache = {}

        def veto_bad(r, d):
            key = (float(r[0]), float(d[0]))
            if key not in vcache:
                vcache[key] = veto.bad(r, d)
            return vcache[key]
        per_night = {n: [np.zeros(len(sf)), np.zeros(len(sf))] for n in nights}
        done = {}
        for i, w in W:
            if (w.visit, "x") in done and np.all(done[(w.visit, "x")]):
                continue
            f, e = w.phot(ra_[:, i], de_[:, i])
            got = done.setdefault((w.visit, "x"), np.zeros(len(sf), bool))
            f = np.where(got, np.nan, f)
            if w.tmpl is not None:
                tf, te = w.phot(ra_[:, i], de_[:, i], img=np.nan_to_num(w.tmpl, nan=0.0), rms=w.tmpl_rms)
                tv = np.where(np.isfinite(tf), te ** 2, np.nan)
                # template pixels that were NaN -> treat as no template there
                xx, yy = w.w.all_world2pix(ra_[:, i], de_[:, i], 0)
                inside = (xx >= 0) & (xx < w.nx) & (yy >= 0) & (yy < w.ny)
                tnan = np.ones(len(sf), bool)
                tnan[inside] = np.isnan(w.tmpl[np.clip(np.round(yy[inside]).astype(int), 0, w.ny - 1),
                                                np.clip(np.round(xx[inside]).astype(int), 0, w.nx - 1)])
                has = np.isfinite(tf) & ~tnan
            else:
                tf = np.full(len(sf), np.nan); tv = tf.copy(); has = np.zeros(len(sf), bool)
            d = np.where(has, f - tf, f)
            v = np.where(has, e ** 2 + tv, e ** 2)
            with np.errstate(all="ignore"):
                bright = has & (np.abs(tf) / np.sqrt(tv) > 20)
            ok = np.isfinite(d) & np.isfinite(v) & ~bright & ~veto_bad(ra_[:, i], de_[:, i])
            done[(w.visit, "x")] = got | ok
            per_night[w.night][0][ok] += d[ok] / v[ok]
            per_night[w.night][1][ok] += 1 / v[ok]
        num = sum(p[0] for p in per_night.values()); den = sum(p[1] for p in per_night.values())
        nn = sum((p[1] > 0).astype(int) for p in per_night.values())
        with np.errstate(all="ignore"):
            snr = np.where((den > 0) & (nn >= 2), num / np.sqrt(den), np.nan)
            pn = {n: np.where(p[1] > 0, p[0] / np.sqrt(p[1]), np.nan) for n, p in per_night.items()}
        return snr, pn, num / np.where(den > 0, den, np.nan)

    snr, pn, flux = curve((0.0, 0.0))
    k = int(np.nanargmax(snr))
    fwhm_as = float(np.median([w.fwhm_px for _, w in W])) * 0.168
    norm = 2 * np.pi * (np.median([w.fwhm_px for _, w in W]) / 2.355) ** 2
    peak = dict(s=float(sf[k]), snr=float(snr[k]), per_night_snr={n: float(v[k]) for n, v in pn.items()},
                r_equiv=float(30 - 2.5 * np.log10(flux[k] * norm)) if flux[k] > 0 else None,
                sig_s=float(fwhm_as / 2.355 / max(snr[k], 1) / scale), ra=float(RA[k, 0]), dec=float(DE[k, 0]))
    print("peak", peak, flush=True)
    rng = np.random.default_rng(SEED)
    bl = []
    blM = []
    with np.errstate(all="ignore"):
        mn0 = np.min(np.array([np.where(np.isfinite(v), v, -np.inf) for v in pn.values()]), 0)
    M_true = float(np.max(mn0)); s_M = float(sf[int(np.argmax(mn0))])
    print("M_true", M_true, "at s", s_M, flush=True)
    shifts = []
    for b in range(nblank):
        a = rng.uniform(0, 2 * np.pi); r = rng.uniform(10, 40)
        shifts.append((r * np.cos(a), r * np.sin(a)))
    lo, hi = [int(x) for x in os.environ.get("BLANK_RANGE", f"0,{nblank}").split(",")]
    perrec = []
    for b in range(lo, hi):
        sh = shifts[b]
        s_, pn_, _ = curve(sh)
        if np.isfinite(s_).any():
            bl.append(float(np.nanmax(s_)))
            with np.errstate(all="ignore"):
                mn = np.min(np.array([np.where(np.isfinite(v), v, -np.inf) for v in pn_.values()]), 0)
            blM.append(float(np.max(mn)))
            perrec.append(dict(i=b, shift=list(sh), max_snr=bl[-1], M=blM[-1]))
        if os.environ.get("BLANK_RANGE"):
            json.dump(perrec, open(os.path.join(D.WORK, f"subaru_blanks_{lo}_{hi}.json"), "w"))
            print("blank", b + 1, flush=True)
            continue
        if b % 25 == 24:
            print("blank", b + 1, flush=True)
    if os.environ.get("BLANK_RANGE"):
        return
    bl = np.array(bl)
    # H3: Codex claims on this LOV (read only after the blind peak is fixed above)
    obs = json.load(open(os.path.join(D.RES, "r2_obs.json")))
    cl = []
    for o in [o for o in obs if o["site"] == "subaru"]:
        i = min(range(len(utcs)), key=lambda j: abs(R.tdb(utcs[j]) - o["tdb"]))
        d = np.hypot((RA[:, i] - o["ra"]) * np.cos(np.radians(o["dec"])), DE[:, i] - o["dec"]) * 3600
        cl.append(dict(utc=o.get("utc"), nearest_warp_utc=utcs[i], dt_hours=float((R.tdb(utcs[i]) - o["tdb"]) * 24),
                       s=float(sf[int(np.argmin(d))]), perp_arcsec=float(d.min())))
    H1 = bool(len(bl) and np.mean(bl >= peak["snr"]) < 0.01)
    H2 = sum(v >= 3 for v in peak["per_night_snr"].values()) >= 3
    out = dict(peak=peak, n_warps=len(W), arcsec_per_sigma=float(scale), frac_usable=float(np.mean(np.isfinite(snr))),
               blank=dict(n=len(bl), median=float(np.median(bl)), q95=float(np.percentile(bl, 95)), q99=float(np.percentile(bl, 99)),
                          p_ge_peak=float(np.mean(bl >= peak["snr"]))),
               H1=H1, H2=bool(H2),
               HA2=dict(M_true=M_true, s=s_M, blank_median=float(np.median(blM)), blank_q99=float(np.percentile(blM, 99)),
                        blank_max=float(np.max(blM)), p_ge=float(np.mean(np.array(blM) >= M_true)), n=len(blM), posthoc=True), verdict="支持" if H1 and H2 else ("弱支持" if H1 or H2 else "不支持"), codex_on_lov=cl)
    print(json.dumps({k: v for k, v in out.items() if k != "codex_on_lov"}, ensure_ascii=False))
    for c in cl:
        print("codex", c)
    json.dump(out, open(os.path.join(D.RES, os.environ.get("SUBARU_OUT", "r3_subaru.json")), "w"), indent=1, ensure_ascii=False)
    np.savez(os.path.join(D.WORK, "subaru_curve.npz"), s=sf, snr=snr, **{f"n_{n}": v for n, v in pn.items()})


if __name__ == "__main__":
    main()
