"""R3 CFHT (zero-trust review of P1-574): our own cutouts and measurements at positions predicted by OUR orbit
(LOV of 2020 Subaru claims + 2023 ours, at the DES-aligned s = 2.165; no CFHT input; results/r3_cfht_pred.json).

Per frame: background (SEP), Gaia shift of the archive WCS, Gaussian-PSF forced flux at the prediction, a local peak
search within 4" (prediction uncertainty along-track ~2.7" in 2003/2004, ~0.2" in 2017), 200 blank positions in the same
cutout (same LS DR10 veto as A1, seed 20261216), and the intra-night motion test: the flux at a frame's own predicted
position vs. the flux at the OTHER same-night frame's predicted position (a static source gives both; a mover only the own).

usage: python3 r3_cfht.py fetch | measure
"""
import json
import os
import sys
import urllib.parse
import urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r3_des as D    # noqa: E402

W = os.path.join(os.path.dirname(D.WORK), "cfht")
os.makedirs(W, exist_ok=True)
URL = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync"
P = json.load(open(os.path.join(D.RES, "r3_cfht_pred.json")))["pred"]
RAD = 75.0


def prod(p):
    return p["src"].split()[-1]


def cmd_fetch():
    for p in P:
        f = os.path.join(W, prod(p) + ".fits")
        if os.path.exists(f):
            continue
        q = dict(ID=f"cadc:CFHT/{prod(p)}.fits.fz", CIRCLE=f"{p['pred_ra']} {p['pred_dec']} {RAD / 3600}")
        for k in range(4):
            try:
                raw = urllib.request.urlopen(URL + "?" + urllib.parse.urlencode(q), timeout=300).read()
                open(f, "wb").write(raw)
                print(prod(p), len(raw), flush=True)
                break
            except Exception as ex:     # noqa: BLE001
                print("retry", prod(p), k, ex, flush=True)


def load(p):
    import sep
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.spatial import cKDTree
    hl = fits.open(os.path.join(W, prod(p) + ".fits"))
    best = None
    for h in hl:
        if h.data is None or h.data.ndim != 2 or min(h.data.shape) < 50:
            continue
        w = WCS(h.header)
        x, y = w.all_world2pix(p["pred_ra"], p["pred_dec"], 0)
        ny, nx = h.data.shape
        if 15 < x < nx - 15 and 15 < y < ny - 15:
            best = (h, w)
            break
    if best is None:
        return None
    h, w = best
    ph = hl[0].header
    data = np.ascontiguousarray(h.data.astype(np.float32))
    bad = ~np.isfinite(data) | (data == 0)
    data[bad] = 0
    bkg = sep.Background(data, mask=bad, bw=32, bh=32)
    sub = data - bkg.back()
    rms = float(bkg.globalrms)
    ny, nx = sub.shape
    rc, dc = w.all_pix2world(nx / 2, ny / 2, 0)
    from astropy.time import Time
    yr = Time(p["utc"].replace("Z", ""), scale="utc").decimalyear
    G = D.gaia(round(float(rc), 3), round(float(dc), 3), 0.03, yr)
    obj = sep.extract(sub, 8, err=rms, mask=bad, minarea=6)
    ora, ode = w.all_pix2world(obj["x"], obj["y"], 0)
    dx = dy = 0.0
    ng = 0
    if len(G) >= 3 and len(obj) >= 3:
        cd = np.cos(np.radians(float(dc)))
        tr = cKDTree(np.c_[G[:, 0] * cd, G[:, 1]])
        dd, ii = tr.query(np.c_[ora * cd, ode], distance_upper_bound=1.5 / 3600)
        m = np.isfinite(dd)
        ng = int(m.sum())
        if ng >= 3:
            dx = float(np.median(G[ii[m], 0] - ora[m])); dy = float(np.median(G[ii[m], 1] - ode[m]))
    # FWHM from bright unsaturated compact sources
    good = (obj["flag"] == 0) & (obj["peak"] > 20 * rms) & (obj["peak"] < 2e4)
    fw = float(np.median(2.355 * np.sqrt(obj["a"][good] * obj["b"][good]))) if good.sum() >= 3 else 4.0
    zp = ph.get("PHOTZP") or h.header.get("PHOTZP")
    return dict(img=sub, bad=bad, rms=rms, w=w, dx=dx, dy=dy, ngaia=ng, fwhm_px=fw, zp=float(zp) if zp else None,
                filt=str(ph.get("FILTER", "")), exptime=float(ph.get("EXPTIME", 0)), nx=nx, ny=ny,
                pixscale=float(abs(w.pixel_scale_matrix[0, 0]) * 3600) or 0.187)


def phot(F, x, y):
    H = 7
    sg = F["fwhm_px"] / 2.355
    xi, yi = int(round(x)), int(round(y))
    if not (H + 1 < xi < F["nx"] - H - 2 and H + 1 < yi < F["ny"] - H - 2):
        return np.nan, np.nan
    oy, ox = np.mgrid[-H:H + 1, -H:H + 1]
    X = xi + ox; Y = yi + oy
    Pm = np.exp(-((X - x) ** 2 + (Y - y) ** 2) / (2 * sg * sg))
    B = F["bad"][Y, X]
    if (B & (np.hypot(X - x, Y - y) < F["fwhm_px"])).any():
        return np.nan, np.nan
    Pm = np.where(B, 0, Pm)
    s2 = (Pm * Pm).sum()
    return float((Pm * F["img"][Y, X]).sum() / s2), float(F["rms"] / np.sqrt(s2))


def sky2pix(F, ra, dec):
    x, y = F["w"].all_world2pix(ra - F["dx"], dec - F["dy"], 0)
    return float(x), float(y)


def local_peak(F, x0, y0, r_as):
    r = r_as / F["pixscale"]
    best = (-np.inf, x0, y0)
    for yy in np.arange(y0 - r, y0 + r + 1e-6, 0.5):
        for xx in np.arange(x0 - r, x0 + r + 1e-6, 0.5):
            if np.hypot(xx - x0, yy - y0) > r:
                continue
            f, e = phot(F, xx, yy)
            if np.isfinite(f) and f / e > best[0]:
                best = (f / e, xx, yy)
    return best


def cmd_measure():
    rng = np.random.default_rng(20261216)
    out = []
    frames = {prod(p): (p, load(p)) for p in P}
    for name, (p, F) in frames.items():
        if F is None:
            out.append(dict(product=name, status="no pixels at prediction"))
            print(name, "no pixels")
            continue
        x0, y0 = sky2pix(F, p["pred_ra"], p["pred_dec"])
        f0, e0 = phot(F, x0, y0)
        r_search = 4.0 if p["epoch"] in ("2003", "2004") else 1.0
        pk = local_peak(F, x0, y0, r_search)
        pra, pde = F["w"].all_pix2world(pk[1], pk[2], 0)
        pra += F["dx"]; pde += F["dy"]
        off = (((pra - p["pred_ra"]) * np.cos(np.radians(p["pred_dec"])) * 3600), (pde - p["pred_dec"]) * 3600)
        coff = (((pra - p["claim_ra"]) * np.cos(np.radians(p["pred_dec"])) * 3600), (pde - p["claim_dec"]) * 3600)
        # blanks: same search, random centres >= 8" from the prediction, LS veto at the centre
        ver = D.LSVeto(np.array([p["pred_ra"]]), np.array([p["pred_dec"]]), margin_as=RAD)
        bl = []
        tries = 0
        while len(bl) < 200 and tries < 5000:
            tries += 1
            bx = rng.uniform(20, F["nx"] - 20); by = rng.uniform(20, F["ny"] - 20)
            if np.hypot(bx - x0, by - y0) * F["pixscale"] < 8:
                continue
            bra, bde = F["w"].all_pix2world(bx, by, 0)
            if ver.bad(np.array([bra + F["dx"]]), np.array([bde + F["dy"]]))[0]:
                continue
            b = local_peak(F, bx, by, r_search)
            if np.isfinite(b[0]):
                bl.append(b[0])
        static = bool(ver.bad(np.array([pra]), np.array([pde]))[0])
        rec = dict(product=name, epoch=p["epoch"], utc=p["utc"], filter=F["filt"], exptime=F["exptime"], ngaia=F["ngaia"],
                   fwhm_arcsec=F["fwhm_px"] * F["pixscale"], forced_snr=f0 / e0 if np.isfinite(f0) else None,
                   peak_snr=pk[0], peak_offset_from_our_pred_EN=[round(off[0], 3), round(off[1], 3)],
                   peak_offset_from_codex_claim_EN=[round(coff[0], 3), round(coff[1], 3)],
                   ls_source_within_veto=static, n_blank=len(bl),
                   blank_q95=float(np.percentile(bl, 95)) if bl else None,
                   p_blank_ge_peak=float(np.mean(np.array(bl) >= pk[0])) if bl else None,
                   mag=(F["zp"] - 2.5 * np.log10(f0 * 2 * np.pi * (F["fwhm_px"] / 2.355) ** 2)) if (F["zp"] and f0 > 0) else None)
        out.append(rec)
        print(name, p["epoch"], F["filt"], "forced S/N %.2f  peak S/N %.2f  off-pred %s  off-claim %s  blank q95 %.2f  P %.3f  LSveto %s" % (
            rec["forced_snr"] or np.nan, pk[0], rec["peak_offset_from_our_pred_EN"], rec["peak_offset_from_codex_claim_EN"],
            rec["blank_q95"] or np.nan, rec["p_blank_ge_peak"] or np.nan, static), flush=True)
    # intra-night motion test for same-night pairs
    pairs = [("761436p", "761448p"), ("727779p", "727793p")]
    for a, b in pairs:
        if frames.get(a, (0, None))[1] is None or frames.get(b, (0, None))[1] is None:
            continue
        pa, Fa = frames[a]; pb, Fb = frames[b]
        res = {}
        for (pn, F), own, other in (((a, Fa), pa, pb), ((b, Fb), pb, pa)):
            fo, eo = phot(F, *sky2pix(F, own["pred_ra"], own["pred_dec"]))
            ft, et = phot(F, *sky2pix(F, other["pred_ra"], other["pred_dec"]))
            sep_as = np.hypot((own["pred_ra"] - other["pred_ra"]) * np.cos(np.radians(own["pred_dec"])), own["pred_dec"] - other["pred_dec"]) * 3600
            res[pn] = dict(own_snr=fo / eo, other_position_snr=ft / et, separation_arcsec=float(sep_as))
        out.append(dict(motion_test=f"{a}/{b}", result=res))
        print("motion", a, b, res)
    json.dump(out, open(os.path.join(D.RES, "r3_cfht.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    {"fetch": cmd_fetch, "measure": cmd_measure, "stack": lambda: None}[sys.argv[1]]()


VETO = os.environ.get("CFHT_VETO", "1") == "1"


def cmd_stack():
    """Shift-and-stack per epoch group: combined S/N = sum(S/N_i)/sqrt(n) at a common sky offset from each frame's own
    prediction, maximised over offsets within r; blanks = the same with every prediction moved by one random common
    sky offset (10-55") so the trial geometry is identical. (Defined after the per-frame results above were seen.)"""
    rng = np.random.default_rng(20261217)
    groups = {"2004": ["761436p", "761448p", "761661p"], "2003": ["727779p", "727793p"], "2017": ["2184180p", "2229134p"]}
    frames = {prod(p): (p, load(p)) for p in P}
    res = {}
    vetoes = {n: D.LSVeto(np.array([p["pred_ra"]]), np.array([p["pred_dec"]]), margin_as=RAD) for n, (p, F) in frames.items()}
    for g, names in groups.items():
        r = 4.0 if g != "2017" else 1.0
        offs = [(dx, dy) for dx in np.arange(-r, r + 1e-6, 0.1) for dy in np.arange(-r, r + 1e-6, 0.1) if np.hypot(dx, dy) <= r]

        def best(shift):
            vals = []
            for dx, dy in offs:
                s = []
                for n in names:
                    p, F = frames[n]
                    cd = np.cos(np.radians(p["pred_dec"]))
                    x, y = sky2pix(F, p["pred_ra"] + (shift[0] + dx) / 3600 / cd, p["pred_dec"] + (shift[1] + dy) / 3600)
                    f, e = phot(F, x, y)
                    ra_ = p["pred_ra"] + (shift[0] + dx) / 3600 / cd
                    de_ = p["pred_dec"] + (shift[1] + dy) / 3600
                    if VETO and vetoes[n].bad(np.array([ra_]), np.array([de_]))[0]:
                        f = np.nan
                    s.append(f / e if np.isfinite(f) else np.nan)
                vals.append(np.nan if np.any(np.isnan(s)) else np.sum(s) / np.sqrt(len(s)))
            vals = np.array(vals)
            if np.all(np.isnan(vals)):
                return None
            k = int(np.nanargmax(vals))
            return float(vals[k]), offs[k]
        t = best((0.0, 0.0))
        bl = []
        while len(bl) < 150:
            a = rng.uniform(0, 2 * np.pi); rr = rng.uniform(10, 55)
            b = best((rr * np.cos(a), rr * np.sin(a)))
            if b:
                bl.append(b[0])
        bl = np.array(bl)
        res[g] = dict(snr=t[0], offset_arcsec=[round(t[1][0], 2), round(t[1][1], 2)], blank_median=float(np.median(bl)),
                      blank_q95=float(np.percentile(bl, 95)), p_blank_ge=float(np.mean(bl >= t[0])), n_blank=len(bl))
        print(g, res[g], flush=True)
    json.dump(res, open(os.path.join(D.RES, f"r3_cfht_stack{'_veto' if VETO else '_noveto'}.json"), "w"), indent=1)


if __name__ == "__main__" and sys.argv[1] == "stack":
    cmd_stack()
