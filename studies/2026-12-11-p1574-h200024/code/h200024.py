"""P1-574 study of ITF tracklet H200024 (see ../PROTOCOL.md).

Steps: tracklet (A), chance (B). Uses the identity pre-check helpers and its unmodified frozen.py.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from astropy.time import Time

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
CFG = json.loads((STUDY / "config/config.json").read_text())
sys.path.insert(0, str(REPO / CFG["precheck_code"]))
import precheck  # noqa: E402
from precheck import frozen, itf_records, offset_en  # noqa: E402

OUT = STUDY / "results"
EXPECTED_G = 25.2


def save(name, obj):
    OUT.mkdir(exist_ok=True)
    (OUT / name).write_text(json.dumps(obj, indent=1, default=float) + "\n")


def fit(mjd, ra, dec):
    """Linear motion in tangent-plane arcsec about the mean point. Returns mean pos, rate (E,N "/h), resid."""
    t0 = mjd.mean()
    ra0, dec0 = np.mean(ra), np.mean(dec)
    en = np.array([offset_en(r, d, ra0, dec0) for r, d in zip(ra, dec)])
    dt = (mjd - t0) * 24.0
    if len(mjd) < 2 or np.ptp(dt) == 0:
        return dict(t=t0, ra=ra0, dec=dec0, rate_en=[np.nan, np.nan], resid=np.zeros((len(mjd), 2)))
    A = np.stack([np.ones_like(dt), dt], axis=1)
    ce, *_ = np.linalg.lstsq(A, en[:, 0], rcond=None)
    cn, *_ = np.linalg.lstsq(A, en[:, 1], rcond=None)
    resid = en - np.stack([A @ ce, A @ cn], axis=1)
    ra_m = ra0 + ce[0] / 3600 / np.cos(np.deg2rad(dec0))
    dec_m = dec0 + cn[0] / 3600
    return dict(t=t0, ra=ra_m, dec=dec_m, rate_en=[ce[1], cn[1]], resid=resid)


def pa(rate_en):
    return float(np.rad2deg(np.arctan2(rate_en[0], rate_en[1])) % 360)


def night(itf):
    keys, codes, mjd, ra, dec, _, _ = itf_records(itf, 2019, 2019)
    keys, codes = np.array(keys), np.array(codes)
    lo, hi = CFG["night_mjd_utc"]
    m = (codes == CFG["observatory"]) & (mjd >= lo) & (mjd < hi)
    return keys[m], mjd[m], ra[m], dec[m]


def cmd_tracklet(a):
    rec = json.loads((REPO / "studies/2026-12-11-p1574-identity-precheck/results/posthoc_tracklet_H200024.json").read_text())
    lines = rec["observations"]
    mjd, ra, dec, mag = [], [], [], []
    for L in lines:
        y, mo, d = int(L[15:19]), int(L[20:22]), float(L[23:32])
        mjd.append(Time(f"{y}-{mo:02d}-{int(d):02d}", scale="utc").mjd + d - int(d))
        r, dd = precheck.parse_sexa(L[32:44], L[44:56])
        ra.append(r); dec.append(dd)
        mag.append(float(L[65:70]))
    mjd, ra, dec, mag = map(np.array, (mjd, ra, dec, mag))
    f = fit(mjd, ra, dec)
    res = np.hypot(*f["resid"].T)
    out = dict(lines=lines, mean_mjd_utc=f["t"], mean_ra=f["ra"], mean_dec=f["dec"],
               rate_arcsec_h=float(np.hypot(*f["rate_en"])), pa_deg=pa(f["rate_en"]),
               resid_en_arcsec=f["resid"].tolist(), resid_rms_arcsec=float(np.sqrt(np.mean(res ** 2))),
               resid_max_arcsec=float(res.max()), mags=mag.tolist(), mag_mean=float(mag.mean()),
               mag_sd=float(mag.std(ddof=1)), expected_g=EXPECTED_G, span_h=float(np.ptp(mjd) * 24))
    print(json.dumps({k: v for k, v in out.items() if k not in ("lines", "resid_en_arcsec")}, default=float))
    save("tracklet.json", out)


def cmd_chance(a):
    tr = json.loads((OUT / "tracklet.json").read_text())
    keys, mjd, ra, dec = night(a.itf)
    snap = json.loads((REPO / CFG["orbit_snapshot"]).read_text())
    t_mean = Time(tr["mean_mjd_utc"], format="mjd", scale="utc")
    pos, cov, rate = precheck.predict(snap, a.kernel, [t_mean.isot], "subaru")
    ref = rate[0]
    # frozen ellipse widened by 30", area
    _, semi = precheck.ellipse_ok(np.zeros(2), cov[0], CFG["ellipse_widening_arcsec"])
    ell_area_deg2 = np.pi * semi[0] * semi[1] / 3600 ** 2
    circ1_deg2 = np.pi * 1.0 / 3600 ** 2

    trk = []
    for k in np.unique(keys):
        s = keys == k
        f = fit(mjd[s], ra[s], dec[s])
        r = float(np.hypot(*f["rate_en"]))
        ok_r = abs(r - np.hypot(*ref)) <= CFG["rate_tolerance_fraction"] * np.hypot(*ref)
        dpa = abs((pa(f["rate_en"]) - pa(ref) + 180) % 360 - 180) if np.isfinite(r) else np.nan
        trk.append(dict(id=str(k), n=int(s.sum()), ra=f["ra"], dec=f["dec"], rate=r,
                        pa=pa(f["rate_en"]) if np.isfinite(r) else None,
                        motion_match=bool(np.isfinite(r) and ok_r and dpa <= CFG["pa_tolerance_deg"])))
    cx, cy = tr["mean_ra"], tr["mean_dec"]

    def sep(r1, d1):
        return np.hypot(((r1 - cx + 180) % 360 - 180) * np.cos(np.deg2rad(cy)), d1 - cy)

    cell = CFG["coverage_cell_deg"]
    rec_sep = sep(ra, dec)
    radii = {}
    for R in CFG["density_radii_deg"]:
        inside = rec_sep <= R
        cells = {(int(np.floor((r - cx) * np.cos(np.deg2rad(cy)) / cell)), int(np.floor((d - cy) / cell)))
                 for r, d in zip(ra[inside], dec[inside])}
        a_cov = len(cells) * cell ** 2
        m = [t for t in trk if t["id"] != CFG["tracklet_id"] and t["motion_match"] and sep(t["ra"], t["dec"]) <= R]
        n_all = sum(1 for t in trk if t["id"] != CFG["tracklet_id"] and sep(t["ra"], t["dec"]) <= R)
        rho = max(len(m), 1) / a_cov if a_cov > 0 else np.nan
        lam = rho * ell_area_deg2
        radii[str(R)] = dict(n_records=int(inside.sum()), n_tracklets_other=n_all, n_motion_matched=len(m),
                             matched=m, covered_area_deg2=a_cov, density_per_deg2=rho,
                             lambda_frozen_ellipse=lam, p_chance=float(1 - np.exp(-lam)),
                             lambda_1arcsec_circle=rho * circ1_deg2,
                             density_all_tracklets_per_deg2=n_all / a_cov if a_cov > 0 else np.nan)
        print(R, {k: v for k, v in radii[str(R)].items() if k != "matched"})
    ps = [v["p_chance"] for v in radii.values()]
    verdict = ("coincidence unlikely" if all(p < 0.01 for p in ps) else
               "coincidence not excluded" if any(p >= 0.05 for p in ps) else "inconclusive")
    rates = np.array([t["rate"] for t in trk if np.isfinite(t["rate"])])
    out = dict(night_records=int(len(keys)), night_tracklets=len(trk),
               night_ra_range=[float(ra.min()), float(ra.max())], night_dec_range=[float(dec.min()), float(dec.max())],
               rate_percentiles_arcsec_h=np.percentile(rates, [5, 25, 50, 75, 95]).tolist(),
               n_slow_lt_5arcsec_h=int(np.sum(rates < 5)),
               id_prefixes=sorted({t["id"][:1] for t in trk}),
               predicted=dict(ra=float(pos[0, 0]), dec=float(pos[0, 1]), rate=float(np.hypot(*ref)), pa=pa(ref)),
               ellipse_semi_axes_arcsec=semi, ellipse_area_deg2=ell_area_deg2,
               radii=radii, verdict=verdict)
    print("verdict", verdict, out["night_records"], out["night_tracklets"], out["rate_percentiles_arcsec_h"])
    save("chance.json", out)


# ---------------- step C (amendment 1) ----------------
VISITS = {190194: "2019-11-01T06:09:36.0015", 190250: "2019-11-01T07:18:46.2065", 190262: "2019-11-01T07:37:09.6245",
          190336: "2019-11-01T09:43:45.901", 190348: "2019-11-01T10:02:04.188", 190402: "2019-11-01T11:38:15.879"}
REPORTED = {190250: 0, 190262: 1, 190336: 2, 190348: 3, 190402: 4}  # visit -> ITF line index
PDR3 = "https://hsc-release.mtk.nao.ac.jp/das_cutout/pdr3/cgi-bin/cutout"
HSCLA = "https://hscla.mtk.nao.ac.jp/das_cutout/la2020/cgi-bin/cutout"
AUTH = ("proxy-injected", "proxy-injected")  # credentials are injected by the network proxy


def expected_positions(a):
    tr = json.loads((OUT / "tracklet.json").read_text())
    mjd_itf, ra_itf, dec_itf = [], [], []
    for L in tr["lines"]:
        y, mo, d = int(L[15:19]), int(L[20:22]), float(L[23:32])
        mjd_itf.append(Time(f"{y}-{mo:02d}-{int(d):02d}", scale="utc").mjd + d - int(d))
        r, dd = precheck.parse_sexa(L[32:44], L[44:56])
        ra_itf.append(r); dec_itf.append(dd)
    re_, rn = None, None
    # step-A linear motion
    f = fit(np.array(mjd_itf), np.array(ra_itf), np.array(dec_itf))
    re_, rn = f["rate_en"]
    d16 = json.loads((REPO / CFG["orbit_2016_2023"]).read_text())
    snap16 = dict(t0_tdb=d16["t0_tdb"], symmetric_states=[d16["state"]] * 13, alternatives={})
    times = Time(list(VISITS.values()), scale="utc")
    p16, _, _ = frozen.project(snap16, a.kernel, times, "subaru", alternatives=False)
    out = {}
    for (v, iso), q16 in zip(VISITS.items(), p16):
        t = Time(iso, scale="utc").mjd
        if v in REPORTED:
            k = REPORTED[v]; t0, r0, d0 = mjd_itf[k], ra_itf[k], dec_itf[k]; src = "ITF position moved to DATE-AVG"
        else:
            t0, r0, d0 = f["t"], f["ra"], f["dec"]; src = "step-A linear motion extrapolated"
        dt = (t - t0) * 24
        ra = r0 + re_ * dt / 3600 / np.cos(np.deg2rad(d0)); dec = d0 + rn * dt / 3600
        out[v] = dict(utc=iso, ra=float(ra), dec=float(dec), source=src,
                      orbit_2016_2023=[float(q16[0]), float(q16[1])],
                      orbit_minus_expected_en_arcsec=offset_en(q16[0], q16[1], ra, dec).tolist())
    return out


def fetch_warps(url, ra, dec, filt, rerun, dest, semi=20):
    import io, tarfile
    import requests
    from astropy.io import fits
    cached = sorted(dest.glob("warp-*.fits")) if dest.exists() else []
    if cached:
        return 200, {int(f.stem.split("-")[-1]): fits.open(f) for f in cached}
    for attempt in range(4):
        try:
            r = requests.get(url, auth=AUTH, timeout=600, params=dict(
                ra=f"{ra}deg", dec=f"{dec}deg", sw=f"{semi}arcsec", sh=f"{semi}arcsec", type="warp",
                filter=filt, rerun=rerun, image="true", mask="true", variance="true"))
            if r.status_code == 404:
                return 404, {}
            if r.status_code == 200:
                break
        except requests.RequestException:
            pass
        time.sleep(10 * (attempt + 1))
    else:
        return getattr(r, "status_code", None), {}
    dest.mkdir(parents=True, exist_ok=True)
    out = {}
    with tarfile.open(fileobj=io.BytesIO(r.content)) as tf:
        for m in tf.getmembers():
            if m.isfile() and m.name.endswith(".fits"):
                b = tf.extractfile(m).read()
                v = int(Path(m.name).stem.split("-")[-1])
                (dest / Path(m.name).name).write_bytes(b)
                out[v] = fits.open(io.BytesIO(b))
    return 200, out


def measure(hdul, ra, dec, exclude=(), seed=0):
    """Amendment-1 aperture photometry and centroid at (ra, dec)."""
    from astropy.wcs import WCS
    from astropy.stats import sigma_clipped_stats
    img = hdul[1].data.astype(float)
    msk = hdul[2].data if len(hdul) > 2 else np.zeros_like(img, dtype=int)
    w = WCS(hdul[1].header)
    scale = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600)
    yy, xx = np.indices(img.shape)
    x0, y0 = w.world_to_pixel_values(ra, dec)
    x0, y0 = float(x0), float(y0)
    inside = 0 <= x0 < img.shape[1] and 0 <= y0 < img.shape[0]
    if not inside:
        return dict(inside=False)
    rpix = 1.0 / scale

    def phot(xc, yc):
        r = np.hypot(xx - xc, yy - yc)
        ann = (r >= 3 / scale) & (r <= 5 / scale) & np.isfinite(img)
        _, bkg, _ = sigma_clipped_stats(img[ann], sigma=3)
        ap = r <= rpix
        return float(np.nansum(img[ap] - bkg)), bkg, ap
    flux, bkg, ap0 = phot(x0, y0)
    bad_ap = bool(np.any(~np.isfinite(img[ap0])))
    # random apertures
    rng = np.random.default_rng(seed)
    excl = [(x0, y0)] + [tuple(map(float, w.world_to_pixel_values(r, d))) for r, d in exclude]
    fluxes = []
    hard = (msk & ~0) != 0
    tries = 0
    while len(fluxes) < 300 and tries < 20000:
        tries += 1
        xc, yc = rng.uniform(rpix + 1, img.shape[1] - rpix - 2), rng.uniform(rpix + 1, img.shape[0] - rpix - 2)
        if np.hypot(xc - x0, yc - y0) * scale <= 3:
            continue
        # local box (same aperture as a full-image mask, computed faster)
        i0, i1 = int(np.floor(yc - rpix)) - 1, int(np.ceil(yc + rpix)) + 2
        j0, j1 = int(np.floor(xc - rpix)) - 1, int(np.ceil(xc + rpix)) + 2
        i0, j0 = max(i0, 0), max(j0, 0)
        ap = np.hypot(xx[i0:i1, j0:j1] - xc, yy[i0:i1, j0:j1] - yc) <= rpix
        sub, hsub = img[i0:i1, j0:j1][ap], hard[i0:i1, j0:j1][ap]
        if np.any(hsub) or np.any(~np.isfinite(sub)):
            continue
        fluxes.append(float(np.sum(sub - bkg)))
    noise = float(np.std(fluxes, ddof=1)) if len(fluxes) >= 30 else np.nan
    # centroid
    xc, yc = x0, y0
    for _ in range(3):
        r = np.hypot(xx - xc, yy - yc); win = (r <= 1.5 / scale) & np.isfinite(img)
        wt = np.clip(img[win] - bkg, 0, None)
        if wt.sum() <= 0:
            break
        xc, yc = float(np.sum(xx[win] * wt) / wt.sum()), float(np.sum(yy[win] * wt) / wt.sum())
    cra, cdec = w.pixel_to_world_values(xc, yc)
    off = offset_en(float(cra), float(cdec), ra, dec)
    snr = flux / noise if noise and np.isfinite(noise) else np.nan
    h0 = hdul[0].header; h1 = hdul[1].header
    fm0 = h0.get("FLUXMAG0", h1.get("FLUXMAG0"))
    bunit = h1.get("BUNIT", h0.get("BUNIT"))
    mag = None
    if flux > 0 and fm0:
        mag = float(-2.5 * np.log10(flux / fm0))
    elif flux > 0 and bunit and "nJy" in str(bunit):
        mag = float(31.4 - 2.5 * np.log10(flux))
    return dict(inside=True, pixel_scale=scale, flux=flux, noise=noise, n_random=len(fluxes), snr=float(snr),
                centroid_offset_en_arcsec=off.tolist(), centroid_offset_arcsec=float(np.hypot(*off)),
                aperture_has_nan=bad_ap, mag_ab=mag, fluxmag0=fm0, bunit=bunit,
                detected=bool(np.isfinite(snr) and snr >= CFG["pixel_detection_snr"]
                              and np.hypot(*off) <= CFG["pixel_position_tolerance_arcsec"]))


def stamp(hdul, ra, dec, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.wcs import WCS
    img = hdul[1].data.astype(float); w = WCS(hdul[1].header)
    x0, y0 = map(float, w.world_to_pixel_values(ra, dec))
    h = int(round(8 / 0.168))
    sub = img[max(0, int(y0) - h):int(y0) + h, max(0, int(x0) - h):int(x0) + h]
    v = np.nanpercentile(sub, [5, 99.5])
    fig, ax = plt.subplots(figsize=(2.6, 2.8), dpi=150)
    ax.imshow(sub, origin="lower", cmap="gray_r", vmin=v[0], vmax=v[1])
    cx, cy = x0 - max(0, int(x0) - h), y0 - max(0, int(y0) - h)
    ax.add_patch(plt.Circle((cx, cy), 1.0 / 0.168 * 2.0, fill=False, color="tab:red", lw=0.8))
    ax.set_title(title, fontsize=6); ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def cmd_pixels(a):
    exp = expected_positions(a)
    rows = {}
    others = {v: (e["ra"], e["dec"]) for v, e in exp.items()}
    for v, e in exp.items():
        st, warps = fetch_warps(PDR3, e["ra"], e["dec"], "HSC-G", "pdr3_wide", a.work / "pdr3" / str(v))
        if v not in warps:
            rows[v] = dict(expected=e, http=st, error="visit warp not returned"); print(v, st, "missing"); continue
        h = warps[v]
        excl = [p for k, p in others.items() if k != v]
        m = measure(h, e["ra"], e["dec"], exclude=excl, seed=v)
        # same-night empty-sky control: other visits' expected positions >= 3" away
        ctrl = {}
        for k, (ra2, dec2) in others.items():
            if k == v or np.hypot(*offset_en(ra2, dec2, e["ra"], e["dec"])) < 3:
                continue
            mm = measure(h, ra2, dec2, exclude=[(e["ra"], e["dec"])], seed=v + k)
            if mm.get("inside"):
                ctrl[str(k)] = dict(snr=mm["snr"], flux=mm["flux"])
        stamp(h, e["ra"], e["dec"], OUT / f"stamp_{v}.png",
              f"{v} {e['utc'][11:19]} UTC\nS/N {m.get('snr', float('nan')):.1f}" + ("" if v in REPORTED else " (not reported)"))
        rows[v] = dict(expected=e, reported_in_itf=v in REPORTED, **m, empty_sky_control=ctrl)
        print(v, e["utc"][11:19], "S/N %.2f" % m["snr"], "off %.2f" % m["centroid_offset_arcsec"], "det", m["detected"],
              "mag", m["mag_ab"], "ctrl", {k: round(c["snr"], 1) for k, c in ctrl.items()})
    rep = [v for v in REPORTED if rows.get(v, {}).get("detected")]
    save("pixels.json", dict(visits={str(k): v for k, v in rows.items()}, n_reported_detected=len(rep),
                             unreported_190194_detected=bool(rows.get(190194, {}).get("detected"))))


def cmd_stationary(a):
    exp = expected_positions(a)
    ra_c = np.mean([e["ra"] for e in exp.values()]); dec_c = np.mean([e["dec"] for e in exp.values()])
    res = dict(source="HSCLA la2020 warps, all bands tried", filters={}, measurements={})
    for filt in ["HSC-G", "HSC-R", "HSC-R2", "HSC-I", "HSC-I2", "HSC-Z", "HSC-Y"]:
        st, warps = fetch_warps(HSCLA, ra_c, dec_c, filt, "la2020", a.work / "hscla" / filt, semi=30)
        res["filters"][filt] = dict(http=st, visits=sorted(warps))
        for v, h in warps.items():
            hdr = h[1].header; d = str(hdr.get("DATE-AVG", h[0].header.get("DATE-AVG", "")))
            if d.startswith("2019-11-01"):
                continue
            ms = {}
            for k, e in exp.items():
                m = measure(h, e["ra"], e["dec"], seed=v + k)
                if m.get("inside"):
                    ms[str(k)] = dict(snr=m["snr"], flux=m["flux"], centroid_offset_arcsec=m["centroid_offset_arcsec"],
                                      aperture_has_nan=m["aperture_has_nan"])
            res["measurements"][f"{filt}:{v}"] = dict(date_avg=d, positions=ms)
            if 190336 in exp:
                stamp(h, exp[190336]["ra"], exp[190336]["dec"], OUT / f"stationary_{filt}_{v}.png", f"{filt} {v} {d[:10]}")
            print(filt, v, d[:19], {k: round(x["snr"], 1) for k, x in ms.items()})
    # NaN S/N = the aperture is not on valid pixels of that warp (no coverage): not a measurement.
    # (Fix: the first run compared NaN < 4, which is False, and so reported "failed".)
    snrs = [x["snr"] for m in res["measurements"].values() for x in m["positions"].values() if np.isfinite(x["snr"])]
    res["n_warps"] = len(res["measurements"])
    res["valid_per_position"] = {k: sum(1 for m in res["measurements"].values()
                                        if k in m["positions"] and np.isfinite(m["positions"][k]["snr"]))
                                 for k in map(str, exp)}
    res["max_snr"] = float(np.max(snrs)) if snrs else None
    res["passed"] = bool(snrs) and all(s < CFG["pixel_detection_snr"] for s in snrs)
    res["status"] = "not done" if not snrs else ("passed" if res["passed"] else "failed")
    # descriptive: inverse-variance combination of the valid other-epoch measurements per position
    comb = {}
    for k in res["valid_per_position"]:
        f, n = [], []
        for m in res["measurements"].values():
            x = m["positions"].get(k)
            if x and np.isfinite(x["snr"]) and x["snr"] != 0:
                f.append(x["flux"]); n.append(x["flux"] / x["snr"])
        if f:
            f, n = np.array(f), np.array(n); w = 1 / n ** 2
            comb[k] = dict(n=int(len(f)), combined_snr=float(np.sum(f * w) / np.sqrt(np.sum(w))),
                           single_visit_5sigma_mag=float(27 - 2.5 * np.log10(5 * np.median(n))),
                           combined_5sigma_mag=float(27 - 2.5 * np.log10(5 / np.sqrt(np.sum(w)))),
                           zero_point_note="FLUXMAG0 6.31e10 (27.0 AB) from the warp primary header")
    res["combined_descriptive"] = comb
    print("stationary", res["status"], res["max_snr"])
    save("stationary.json", res)


def cmd_montage(a):
    """Descriptive figure: the six 2019-11-01 g visits, 16" x 16", same sky box (centred on the mean expected
    position), with each visit's expected position circled. Reads the cached PDR3 warps."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.io import fits
    from astropy.wcs import WCS
    pix = json.loads((OUT / "pixels.json").read_text())["visits"]
    ra_c = np.mean([v["expected"]["ra"] for v in pix.values()]); dec_c = np.mean([v["expected"]["dec"] for v in pix.values()])
    fig, axs = plt.subplots(1, 6, figsize=(10, 2.2), dpi=200)
    for ax, (v, r) in zip(axs, sorted(pix.items())):
        h = fits.open(a.work / "pdr3" / v / f"warp-{v}.fits")
        img = h[1].data.astype(float); w = WCS(h[1].header)
        xc, yc = map(float, w.world_to_pixel_values(ra_c, dec_c))
        hw = int(round(8 / 0.168))
        sub = img[int(yc) - hw:int(yc) + hw, int(xc) - hw:int(xc) + hw]
        lo, hi = np.nanpercentile(sub, [5, 99.5])
        ax.imshow(sub, origin="lower", cmap="gray_r", vmin=lo, vmax=hi)
        for k, q in pix.items():
            x, y = map(float, w.world_to_pixel_values(q["expected"]["ra"], q["expected"]["dec"]))
            x -= int(xc) - hw; y -= int(yc) - hw
            ax.add_patch(plt.Circle((x, y), 2.0 / 0.168, fill=False, lw=0.8 if k == v else 0.4,
                                    color="tab:red" if k == v else "tab:blue", ls="-" if k == v else ":"))
        ax.set_title(f"{v}  {r['expected']['utc'][11:16]} UTC\nS/N {r['snr']:.1f}" + ("" if r["reported_in_itf"] else "\nnot in ITF"),
                     fontsize=6)
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("HSC-SSP PDR3 g warps, 2019-11-01, 16″ boxes (N up, E left); red: expected position in that visit", fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "montage_2019-11-01.png"); plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["tracklet", "chance", "pixels", "stationary", "montage"])
    p.add_argument("--kernel", type=Path, default=Path("/tmp/euclid-ees-tno-work/kernels/de440s.bsp"))
    p.add_argument("--itf", type=Path, default=Path("/tmp/euclid-ees-tno-work/itf/itf.txt.gz"))
    p.add_argument("--work", type=Path, default=Path("/tmp/euclid-ees-tno-work/h2019"))
    a = p.parse_args()
    globals()["cmd_" + a.step](a)


if __name__ == "__main__":
    main()
