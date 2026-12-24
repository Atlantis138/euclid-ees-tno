"""Directed case study of one object (protocol Section 7): reference visit versus late visit on a fixed predicted track.

No re-centring on the images. Steps: motion fit and its variants, forced fluxes, flux averaged over the track posterior,
end-to-end constant and faded injections on parallel tracks with the same extrapolation error, ratio intervals, image panels.
usage: python s11_case.py --work W --target P1-417 --ref 66305 --late 66308 --out ../results/p1417
"""
import argparse
import json
import os
import pickle
import time
import zlib
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import yaml

import ees_stats as es
from ees_aper import measure_aperture
from ees_geom import D2R, rows
from ees_scene import DEF, local_sky, measure, predict_pixels, scene_design
from ees_tracks import Context, as_function, null_offsets
from s08_controls import SEED, draw_true, inject_images, refit, slim


def contrast(v, ref, late):
    """f_ref, f_late, their covariance; NaN when a visit has no accepted exposure."""
    if ref not in v["visit"] or late not in v["visit"]:
        return None
    a, b = v["visit"].index(ref), v["visit"].index(late)
    q = np.ix_([a, b], [a, b])
    return v["f"][[a, b]], v["C"][q], (int(v["n"][a]), int(v["n"][b]))


def ratio_profile(f, C, grid):
    """Delta chi2 of r = f_late / f_ref with f_ref free (Fieller, signed fluxes)."""
    d = f[1] - grid * f[0]
    return d**2 / (C[1, 1] - 2 * grid * C[0, 1] + grid**2 * C[0, 0])


def limits(grid, dc, lev=3.841):
    q = dc <= lev
    return (float(grid[q].min()), float(grid[q].max())) if q.any() else (np.nan, np.nan)


def bayes_ratio(f, C, prior, rng, n=400000):
    """Posterior of r with non-negative fluxes; prior 'flat' in flux or 'log' in flux above 0.002 microJy."""
    s = rng.multivariate_normal(f, C, n)
    s = s[(s > 0).all(1)]
    w = np.ones(len(s)) if prior == "flat" else 1 / np.maximum(s, 0.002).prod(1)
    r = s[:, 1] / s[:, 0]
    o = np.argsort(r)
    c = np.cumsum(w[o]) / w.sum()
    return [float(r[o][min(np.searchsorted(c, p), len(r) - 1)]) for p in (0.025, 0.16, 0.5, 0.84, 0.975, 0.95)]


G = {}


def init(work, cov, name, cfg):
    G["ctx"] = Context(work, cov)
    G["td"] = G["ctx"].data(name)
    G["trk"] = G["ctx"].track(name)
    G["name"], G["cfg"] = name, cfg


def one_track(a):
    """All injections of one parallel track. Returns empty measurement and one record per (level, draw)."""
    off, levels, K, salt = a
    ctx, td, trk = G["ctx"], G["td"], G["trk"]
    rng = np.random.default_rng([SEED, zlib.crc32(G["name"].encode()), salt, int(abs(off[1] * 1000)), int(abs(off[2] * 1000))])
    m0 = measure(td, as_function(trk, off[1:]), G["cfg"])
    rec = []
    for lab, F, r, late in levels:
        for k in range(K):
            tt = draw_true(trk, rng)
            ft = as_function(tt, off[1:])
            pp = predict_pixels(td, ft, DEF)
            img = inject_images(td, pp, lambda e: F * (r if e.visit in late else 1.0), rng)
            fit = refit(ctx, td, G["name"], pp, img, ft, trk)
            m = None if fit is None else slim(measure(td, as_function(fit, (0.0, 0.0)), G["cfg"], img=img, prep=m0["prep"]))
            rec.append((lab, F, r, m))
    return off, slim(m0), rec


def draw_flux(a):
    """Real target measured on tracks drawn from the posterior of the motion fit."""
    seed, n = a
    td, trk = G["td"], G["trk"]
    rng = np.random.default_rng([SEED, 7, seed])
    m0 = measure(td, as_function(trk), G["cfg"])
    out = []
    for _ in range(n):
        t = draw_true(trk, rng)
        m = measure(td, as_function(t), G["cfg"], prep=m0["prep"])
        out.append((np.array([t.predict(e.mid)[:2] for e in td.exps]), slim(m)))
    return out


def panels(td, trk, m, cfg, offs, F, half=12):
    """Image arrays for the evidence page: data, static model, residual, mask, geometry, constant injection on a parallel track."""
    P = predict_pixels(td, as_function(trk), DEF)
    rng = np.random.default_rng([SEED, 5])
    o = offs[0]
    fo = as_function(trk, o[1:])
    Po = predict_pixels(td, fo, DEF)
    img = inject_images(td, Po, F, rng)
    mo = measure(td, fo, cfg)
    out = []
    pat = {i: p for p in m["prep"][1] for i in p.own}
    pato = {i: p for p in mo["prep"][1] for i in p.own}

    def cut(i, P, pat, im):
        e = td.exps[i]
        x, y = P[i][0], P[i][1]
        ix, iy = int(round(x)), int(round(y))
        n = 2 * half + 1
        yy, xx = np.mgrid[iy - half:iy + half + 1, ix - half:ix + half + 1]
        g = (yy >= 0) & (yy < e.ny) & (xx >= 0) & (xx < 2048)
        sky, r, _ = local_sky(e, x, y)
        d = np.full((n, n), np.nan)
        d[g] = e.sci[yy[g], xx[g]] - sky
        if im is not None and i in im:
            sl, q = im[i]
            j = g & (yy >= sl[0].start) & (yy < sl[0].stop) & (xx >= sl[1].start) & (xx < sl[1].stop)
            d[j] += q[yy[j] - sl[0].start, xx[j] - sl[1].start]
        bad = np.ones((n, n), bool)
        bad[g] = e.bad[yy[g], xx[g]]
        S = np.full((n, n), np.nan)
        if i in pat and i in pat[i].J0:
            X0, J = pat[i].J0[i]
            pg = X0[:, None] + J @ np.array([pat[i].gx, pat[i].gy])
            f = np.hypot(xx - x, yy - y) < DEF["r_data"] + 1.5
            S[f] = scene_design(e.psf, xx[f].astype(float), yy[f].astype(float), pg[0], pg[1], DEF["r_psf"]**2) @ pat[i].mu
        return dict(data=d * e.scale, model=S * e.scale, bad=bad, dx=x - ix, dy=y - iy, rms=r * e.scale)
    for i, e in enumerate(td.exps):
        if P[i][4] < 0:
            continue
        ra, dec, c = trk.predict(e.mid)
        a = td.sky2pix(e, np.array([ra, ra + 1 / 3600 / np.cos(dec * D2R), ra]), np.array([dec, dec, dec + 1 / 3600]))
        J = np.array([[a[0][1] - a[0][0], a[0][2] - a[0][0]], [a[1][1] - a[1][0], a[1][2] - a[1][0]]])
        out.append(dict(key=e.key, mid=e.mid, quad=e.quad, cov_px=J @ c @ J.T, trail=P[i][2:4], real=cut(i, P, pat, None), inj=cut(i, Po, pato, img), J=J,
                        others=[(td.sky2pix(e, *trk.predict(q.mid)[:2])) for q in td.exps], xy=(P[i][0], P[i][1])))
    return out


def snrow(off):
    """Matched-filter flux and error of every visit for one common sky offset from the predicted track. Display and cross-check only."""
    m = measure(G["td"], as_function(G["trk"], off), G["cfg"])
    out = {}
    for vis in dict.fromkeys(e.visit for e in G["td"].exps):
        q = [i for i, e in enumerate(G["td"].exps) if e.visit == vis and m["status"][i] == "ok"]
        if q:
            Ci = np.linalg.inv(m["cov"][np.ix_(q, q)])
            s = Ci.sum()
            out[vis] = (float((Ci @ m["flux"][q]).sum() / s), float(s**-0.5))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--late", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ntrack", type=int, default=40)
    ap.add_argument("--ndraw", type=int, default=50)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "config/config.yaml")
    a = ap.parse_args()
    here = Path(__file__).resolve().parents[1]
    conf = yaml.safe_load(open(a.config))
    cfg, g = conf["engine"], conf["gate"]
    a.out.mkdir(parents=True, exist_ok=True)
    cov = here / "results/coverage_geom.csv"
    init(a.work, cov, a.target, cfg)
    ctx, td, trk = G["ctx"], G["td"], G["trk"]
    rng = np.random.default_rng([SEED, 417])
    t0 = time.time()
    f = as_function(trk)
    m = measure(td, f, cfg)
    v = es.visits(slim(m), g)
    R = dict(target=a.target, ref=a.ref, late=a.late, exposures=[], visits=[], variants={})
    for i, e in enumerate(td.exps):
        c = trk.predict(e.mid)[2]
        w, U = np.linalg.eigh(c)
        R["exposures"].append(dict(key=e.key, mid_mjd=e.mid, quad=e.quad, status=str(m["status"][i]), accepted=bool(i in v["ok"]), flux=float(m["flux"][i]), sig=float(m["var"][i]**0.5), chi=float(m["chi"][i]),
                                   stat=float(m["stat"][i]), estat=float(m["estat"][i]), info=float(m["info"][i]), nmask=int(m["nmask"][i]), flags=int(m["flags"][i]), sky=float(m["sky"][i]),
                                   err_major_mas=1e3 * w[1]**.5, err_minor_mas=1e3 * w[0]**.5, err_pa_deg=float(np.degrees(np.arctan2(U[0, 1], U[1, 1]))), x=float(m["x"][i]), y=float(m["y"][i])))
    for j, vv in enumerate(v["visit"]):
        R["visits"].append(dict(visit=vv, mid_mjd=float(v["t"][j]), n=int(v["n"][j]), flux=float(v["f"][j]), sig=float(v["C"][j, j]**0.5), chi2_within=float(v["chi_in"][j])))
    Q, mu, smu, dof = es.constant_fit(v)
    R["constant_fit"] = dict(Q=Q, dof=dof, mu=mu, sig=smu)
    R["motion"] = dict(chi2=trk.chi2, dof=trk.dof, rate=trk.rate, gamma=float(trk.par[4]), sgamma=float(trk.cov[4, 4]**0.5))
    c0 = contrast(v, a.ref, a.late)
    grid = np.arange(-3, 5.0005, 0.001)
    if c0 is None:
        R["verdict"] = "insufficient"
        json.dump(R, open(a.out / "case.json", "w"), indent=1)
        print("insufficient")
        return
    fv, C, n2 = c0
    D = fv[1] - fv[0]
    sD = float((C[0, 0] + C[1, 1] - 2 * C[0, 1])**0.5)
    R["primary"] = dict(f_ref=float(fv[0]), f_late=float(fv[1]), sig_ref=float(C[0, 0]**.5), sig_late=float(C[1, 1]**.5), n=n2, D=float(D), sig_D=sD, r=float(fv[1] / fv[0]))
    # motion variants: which positions and which curvature
    first = [r for r in ctx.pos[a.target] if r["visit"] != a.ref]
    var = dict(main=trk, no_ref_positions=ctx.track(a.target, drop_visit=a.ref), constant_velocity=ctx.track(a.target, gamma=(0.0, 1e-6)), near_1_30au=ctx.track(a.target, gamma=(1 / 30, 1e-6)), far_1_80au=ctx.track(a.target, gamma=(1 / 80, 1e-6)))
    if var["no_ref_positions"] is not None:
        r = [q for q in ctx.pos[a.target] if q["visit"] == a.ref]
        import importlib
        rp = importlib.import_module("s02_coverage").reported(r)
        L = []
        for k in range(len(r)):
            ra, dec, cc = var["no_ref_positions"].predict(rp[0][k])
            d = np.array([(rp[1][k] - ra) * 3600 * np.cos(dec * D2R), (rp[2][k] - dec) * 3600])
            L.append(dict(dra_mas=1e3 * d[0], ddec_mas=1e3 * d[1], chi2=float(d @ np.linalg.inv(cc + rp[3][k]) @ d), pred_sig_mas=[1e3 * cc[0, 0]**.5, 1e3 * cc[1, 1]**.5]))
        R["holdout_prediction_ref"] = L
    for k, t in var.items():
        if t is None:
            continue
        mk = measure(td, as_function(t), cfg)
        ck = contrast(es.visits(slim(mk), g), a.ref, a.late)
        if ck:
            i = [q for q, e in enumerate(td.exps) if e.visit == a.late][0]
            p, q = t.predict(td.exps[i].mid)[:2], trk.predict(td.exps[i].mid)[:2]
            R["variants"][k] = dict(f_ref=float(ck[0][0]), f_late=float(ck[0][1]), sig_late=float(ck[1][1, 1]**.5), r=float(ck[0][1] / ck[0][0]), n=ck[2], motion_chi2=t.chi2, shift_late_mas=[1e3 * 3600 * (p[0] - q[0]) * np.cos(q[1] * D2R), 1e3 * 3600 * (p[1] - q[1])])
    c = dict(cfg)
    c["use_scene"] = False
    ck = contrast(es.visits(slim(measure(td, f, c)), {**g, "ntemp_min": 0}), a.ref, a.late)
    R["variants"]["no_static_template"] = None if ck is None else dict(f_ref=float(ck[0][0]), f_late=float(ck[0][1]), sig_late=float(ck[1][1, 1]**.5), r=float(ck[0][1] / ck[0][0]), n=ck[2])
    ap_ = measure_aperture(td, predict_pixels(td, f), fbar=m["fbar"])
    pickle.dump(ap_, open(a.out / "aperture.pkl", "wb"))
    # split halves and leave-one-exposure-out of the late visit
    ix = [i for i in v["ok"] if td.exps[i].visit == a.late]
    sub = {}
    for lab, q in [("first_half", ix[:len(ix) // 2]), ("second_half", ix[len(ix) // 2:])] + [(f"without_{td.exps[i].key}", [j for j in ix if j != i]) for i in ix]:
        if q:
            Ci = np.linalg.inv(m["cov"][np.ix_(q, q)])
            sub[lab] = [float((Ci @ m["flux"][q]).sum() / Ci.sum()), float(Ci.sum()**-0.5)]
    R["late_subsets"] = sub
    json.dump(R, open(a.out / "case.json", "w"), indent=1)
    oth = np.array([[float(r["ra_deg"]), float(r["dec_deg"])] for r in rows("positions.csv") if r["target"] != a.target])
    oth = oth[(np.abs(oth[:, 0] - trk.ra0) < 0.05) & (np.abs(oth[:, 1] - trk.dec0) < 0.05)]
    offs = null_offsets(td, trk, oth, rng, n=a.ntrack, step=3.0, bs=(0.0, 4.0, -4.0, 8.0, -8.0, 12.0, -12.0), sep=2.9)
    early = [x["visit"] for x in R["visits"] if x["mid_mjd"] <= max(y["mid_mjd"] for y in R["visits"] if y["visit"] == a.ref) + 1e-6]
    q = [v["visit"].index(x) for x in early]
    Ci = np.linalg.inv(v["C"][np.ix_(q, q)])
    F_early = float((Ci @ v["f"][q]).sum() / Ci.sum())
    late = {e.visit for e in td.exps} - set(early)
    levels = [("const_early", F_early, 1.0, late), ("const_all", max(mu, 1e-3), 1.0, late), ("fade0.5", F_early, 0.5, late), ("fade0.2", F_early, 0.2, late), ("fade0.0", F_early, 0.0, late)]
    jobs = [(o, levels[:2], a.ndraw, 1) for o in offs] + [(o, levels[2:], max(a.ndraw // 5, 2), 2) for o in offs]
    with Pool(a.procs, initializer=init, initargs=(a.work, cov, a.target, cfg)) as pool:
        inj = pool.map(one_track, jobs, chunksize=1)
        draws = sum(pool.map(draw_flux, [(s, 50) for s in range(8)]), [])
        gs = np.arange(-0.6, 0.6001, 0.06)
        z = pool.map(snrow, [(x, y) for y in gs for x in gs], chunksize=8)
        maps = {vis: np.array([q.get(vis, (np.nan, np.nan)) for q in z]).reshape(len(gs), len(gs), 2) for vis in [x["visit"] for x in R["visits"]]}
    # calibration of the contrast with injections
    res = {}
    for lab, F, r, _ in levels:
        L = [es.visits(x[3], g) for o, m0, rec in inj for x in rec if x[0] == lab and x[3] is not None]
        cc = [contrast(x, a.ref, a.late) for x in L]
        cc = [x for x in cc if x is not None]
        d = np.array([x[0][1] - x[0][0] for x in cc])
        s = np.array([(x[1][0, 0] + x[1][1, 1] - 2 * x[1][0, 1])**.5 for x in cc])
        rr = np.array([x[0][1] / x[0][0] for x in cc])
        cv = [limits(grid, ratio_profile(x[0], x[1], grid)) for x in cc[:2000]]
        z = (d - F * (r - 1)) / s
        res[lab] = dict(n=len(d), flux=F, ratio=r, D_mean=float(d.mean()), D_true=F * (r - 1), D_sd=float(d.std()), pull_mean=float(z.mean()), pull_sd=float(z.std()), r_pct=[float(q) for q in np.percentile(rr, [0.1, 2.5, 16, 50, 84, 97.5, 99.9])],
                        coverage95=float(np.mean([p <= r <= q for p, q in cv])), n_reaching_D=int((d <= D).sum()), n_reaching_z=int((d / s <= D / sD).sum()), n_reaching_r=int((rr <= fv[1] / fv[0]).sum()), n_tracks=len(offs))
    R["injections"] = res
    infl = max(1.0, res["const_early"]["pull_sd"], res["const_all"]["pull_sd"], res["fade0.2"]["pull_sd"])      # injections decide whether the errors must be widened
    Cc = C * infl**2
    dc = ratio_profile(fv, Cc, grid)
    R["ratio"] = dict(inflation=infl, r=float(fv[1] / fv[0]), ci68=limits(grid, dc, 1.0), ci95=limits(grid, dc), upper95_one_sided=limits(grid, dc, 2.706)[1], delta_chi2_constant=float(ratio_profile(fv, Cc, np.array([1.0]))[0]),
                      delta_chi2_one_fifth=float(ratio_profile(fv, Cc, np.array([0.2]))[0]), posterior_flat=bayes_ratio(fv, Cc, "flat", rng), posterior_log=bayes_ratio(fv, Cc, "log", rng))
    X = np.array([[contrast(es.visits(d[1], g), a.ref, a.late)[0][k] if contrast(es.visits(d[1], g), a.ref, a.late) else np.nan for k in (0, 1)] for d in draws])
    R["track_posterior_flux"] = dict(n=len(X), f_ref_mean=float(np.nanmean(X[:, 0])), f_ref_sd=float(np.nanstd(X[:, 0])), f_late_mean=float(np.nanmean(X[:, 1])), f_late_sd=float(np.nanstd(X[:, 1])), f_late_max=float(np.nanmax(X[:, 1])))
    nmax = max(res["const_early"]["n_reaching_D"] / res["const_early"]["n"], res["const_all"]["n_reaching_D"] / res["const_all"]["n"])
    nall = min(res["const_early"]["n"], res["const_all"]["n"])
    z = D / (sD * infl)
    from scipy.stats import norm
    p2 = float(2 * norm.sf(abs(z)))
    if min(n2) < 2:
        V = "insufficient"
    elif R["ratio"]["ci95"][1] < 0.5 and nmax < 0.001:
        V = "large fade supported"
    elif p2 < 0.01 and D < 0:
        V = "fade visible, size unclear"
    else:
        V = "constant flux still compatible"
    R["verdict"] = dict(text=V, p_constant_gauss=p2, frac_constant_reaching=nmax, n_injections=nall)
    json.dump(R, open(a.out / "case.json", "w"), indent=1)
    pickle.dump(dict(R=R, main=slim(m), visits=v, inj=inj, draws=draws, maps=maps, map_grid=gs, panels=panels(td, trk, m, cfg, offs, F_early), offs=offs), open(a.work / f"case_{a.target}.pkl", "wb"))
    print(json.dumps(R["verdict"]), f"{time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
