"""Fixed-position forced PSF photometry of P1-574 on DECam instcal CCDs (DES 2016-2018, DECam 2023-2024).

Per CCD: SEP background; WCS refined by a median Gaia DR3 shift; empirical PSF (photutils ePSF) from Legacy
Surveys DR10 point sources; zero point in the native band from the same PSF-fit flux on LS DR10 stars (so the
aperture correction is absorbed); LS DR10 sources near each measurement position are subtracted as PSF models with
their catalogue flux; flux fitted at the FIXED predicted position (amplitude + constant), never centroided.
Errors and biases: the same measurement at random blank positions (empirical sigma), and injected r-band-like
point sources measured at positions offset by draws from the target's positional covariance (flux-loss factor).

Fluxes are in nanomaggies of the native band (AB, m = 22.5 - 2.5 log10 f).

usage: python3 forced.py --config config/config.json --targets results/positions_des.json \
           --pixels $WORK/r3des --work $WORK/phot --out results/forced_des.json
"""
import argparse, json, os, time
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import warnings

warnings.simplefilter("ignore", FITSFixedWarning)
warnings.filterwarnings("ignore", module="astropy.io.fits")
LS = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
PIX = 0.2626


def get(url, path, tries=6, **kw):
    if path.exists():
        return path
    for k in range(tries):
        try:
            r = requests.get(url, timeout=300, **kw)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(r.content)
            os.replace(tmp, path)
            return path
        except requests.RequestException as ex:
            print("retry", k, url, ex, flush=True)
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"failed {url}")


class LSCat:
    """LS DR10 south Tractor sources, per-brick cache (ra, dec, type, flux g r i z, allmask)."""

    def __init__(self, work):
        self.dir = work / "ls"
        self.dir.mkdir(parents=True, exist_ok=True)
        bp = get(f"{LS}/survey-bricks.fits.gz", self.dir / "survey-bricks.fits.gz")
        self.B = fits.getdata(bp)

    def box(self, ralo, rahi, declo, dechi):
        B = self.B
        sel = (B["ra2"] > ralo) & (B["ra1"] < rahi) & (B["dec2"] > declo) & (B["dec1"] < dechi)
        out = []
        for name in B["brickname"][sel]:
            name = name.strip()
            cp = self.dir / f"{name}.npz"
            if not cp.exists():
                f = get(f"{LS}/south/tractor/{name[:3]}/tractor-{name}.fits", self.dir / f"tractor-{name}.fits")
                if f is None:
                    np.savez(cp, ra=np.zeros(0))
                    continue
                d = fits.getdata(f)
                k = d["brick_primary"]
                np.savez(cp, ra=d["ra"][k], dec=d["dec"][k], psf=(d["type"][k] == "PSF"),
                         g=d["flux_g"][k], r=d["flux_r"][k], i=d["flux_i"][k], z=d["flux_z"][k],
                         gaia_g=d["gaia_phot_g_mean_mag"][k], mask=d["maskbits"][k])
                f.unlink()
            z = np.load(cp)
            if len(z["ra"]):
                out.append({k: z[k] for k in z.files})
        if not out:
            return None
        return {k: np.concatenate([o[k] for o in out]) for k in out[0]}


def gaia(work, ra, dec, rad, epoch):
    p = work / "gaia" / f"{ra:.3f}_{dec:.3f}_{rad:.2f}.json"
    p.parent.mkdir(exist_ok=True, parents=True)
    if not p.exists():
        q = (f"SELECT ra, dec, pmra, pmdec FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
             f"CIRCLE('ICRS',{ra},{dec},{rad})) AND phot_g_mean_mag < 20.5")
        for k in range(6):
            try:
                r = requests.post(GAIA, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="json", QUERY=q), timeout=300)
                r.raise_for_status()
                rows = r.json()["data"]
                break
            except (requests.RequestException, KeyError, ValueError) as ex:
                print("gaia retry", k, ex, flush=True)
                time.sleep(5 * (k + 1))
        else:
            raise RuntimeError("gaia failed")
        p.write_text(json.dumps([[a or 0, b or 0, c or 0, d or 0] for a, b, c, d in rows]))
    G = np.array(json.loads(p.read_text())).reshape(-1, 4)
    dt = epoch - 2016.0
    return np.c_[G[:, 0] + G[:, 2] / 3.6e6 / np.cos(np.radians(G[:, 1])) * dt, G[:, 1] + G[:, 3] / 3.6e6 * dt]


class CCD:
    def __init__(self, img_path, dq_path, ext, band, epoch, cfg, lscat, work):
        import sep
        from scipy.spatial import cKDTree
        hl = fits.open(img_path)
        h = hl[ext]
        self.band = band
        self.ext = ext
        d = np.ascontiguousarray(h.data.astype(np.float32))
        bad = ~np.isfinite(d)
        if dq_path and Path(dq_path).exists():
            bad |= fits.open(dq_path)[ext].data > 0
        sat = float(h.header.get("SATURATE", 4e4))
        bad |= d > 0.8 * sat
        d[bad] = 0
        bkg = sep.Background(d, mask=bad, bw=64, bh=64)
        self.img = d - bkg.back()
        self.img[bad] = 0
        self.bad = bad
        self.rms = bkg.rms()
        self.w = WCS(h.header)
        ny, nx = d.shape
        self.nx, self.ny = nx, ny
        self.hdr_zp = hl[0].header.get("MAGZERO")
        self.hdr_fwhm = h.header.get("FWHM")
        rc, dc = self.w.all_pix2world(nx / 2, ny / 2, 0)
        corner = self.w.all_pix2world([0, nx, 0, nx], [0, 0, ny, ny], 0)
        self.box = (min(corner[0]) - 0.01, max(corner[0]) + 0.01, min(corner[1]) - 0.01, max(corner[1]) + 0.01)
        # astrometric refinement: median Gaia offset of SEP detections
        obj = sep.extract(self.img, 8, err=bkg.globalrms, mask=bad, minarea=6)
        G = gaia(work, round(float(rc), 3), round(float(dc), 3), 0.17, epoch)
        ora, ode = self.w.all_pix2world(obj["x"], obj["y"], 0)
        self.dx = self.dy = 0.0
        self.ngaia = 0
        if len(G) > 3 and len(obj) > 3:
            cd = np.cos(np.radians(float(dc)))
            dd, ii = cKDTree(np.c_[G[:, 0] * cd, G[:, 1]]).query(np.c_[ora * cd, ode], distance_upper_bound=1.5 / 3600)
            m = np.isfinite(dd)
            self.ngaia = int(m.sum())
            if self.ngaia >= 5:
                self.dx = float(np.median(G[ii[m], 0] - ora[m]))
                self.dy = float(np.median(G[ii[m], 1] - ode[m]))
        # LS catalogue on this CCD
        self.cat = lscat.box(*self.box)
        x, y = self.sky2pix(self.cat["ra"], self.cat["dec"])
        on = (x > -20) & (x < nx + 20) & (y > -20) & (y < ny + 20)
        self.cat = {k: v[on] for k, v in self.cat.items()}
        self.cx, self.cy = x[on], y[on]
        self.cflux = self.cat[band]
        self.psf, self.nstar = self.build_psf(cfg)
        self.zp, self.zp_scatter, self.nzp = self.calibrate(cfg)

    def sky2pix(self, ra, dec):
        x, y = self.w.all_world2pix(np.asarray(ra) - self.dx, np.asarray(dec) - self.dy, 0)
        return x, y

    def stars(self, cfg, mlo, mhi):
        from scipy.spatial import cKDTree
        m = 22.5 - 2.5 * np.log10(np.clip(self.cflux, 1e-9, None))
        t = cKDTree(np.c_[self.cx, self.cy])
        nn = np.array([len(t.query_ball_point([x, y], cfg["isolation_arcsec"] / PIX)) for x, y in zip(self.cx, self.cy)])
        H = cfg["stamp_half_px"]
        ok = (self.cat["psf"] & (m > mlo) & (m < mhi) & (nn == 1) & (self.cat["mask"] == 0) &
              (self.cx > H + 2) & (self.cx < self.nx - H - 3) & (self.cy > H + 2) & (self.cy < self.ny - H - 3))
        ix = np.flatnonzero(ok)
        good = []
        for k in ix:
            xi, yi = int(round(self.cx[k])), int(round(self.cy[k]))
            if not self.bad[yi - H:yi + H + 1, xi - H:xi + H + 1].any():
                good.append(k)
        return np.array(good, int)

    def build_psf(self, cfg):
        from astropy.nddata import NDData
        from astropy.table import Table
        from photutils.psf import EPSFBuilder, extract_stars
        ix = self.stars(cfg, *cfg["psf_star_mag_range"])
        if len(ix) < cfg["psf_min_stars"]:
            return None, len(ix)
        ix = ix[np.argsort(-self.cflux[ix])][:cfg["psf_max_stars"]]
        H = cfg["stamp_half_px"]
        st = extract_stars(NDData(self.img), Table(dict(x=self.cx[ix], y=self.cy[ix])), size=2 * H + 1)
        epsf, _ = EPSFBuilder(oversampling=2, maxiters=8, progress_bar=False)(st)
        return epsf, len(ix)

    def model(self, x, y, H):
        """PSF rendered at (x, y) on the stamp around round(x), round(y); normalised to unit total flux."""
        xi, yi = int(round(x)), int(round(y))
        yy, xx = np.mgrid[yi - H:yi + H + 1, xi - H:xi + H + 1]
        return xi, yi, self.psf.evaluate(xx, yy, flux=1.0, x_0=x, y_0=y)

    def fit_flux(self, x, y, cfg, img=None, subtract_ls=True):
        """Amplitude of the unit-flux PSF + constant at fixed (x, y); counts. NaN if masked/off-chip."""
        img = self.img if img is None else img
        H = cfg["fit_half_px"]
        if not (H + 2 < x < self.nx - H - 3 and H + 2 < y < self.ny - H - 3):
            return np.nan
        xi, yi, P = self.model(x, y, H)
        yy, xx = np.mgrid[yi - H:yi + H + 1, xi - H:xi + H + 1]
        D = img[yi - H:yi + H + 1, xi - H:xi + H + 1].astype(float).copy()
        B = self.bad[yi - H:yi + H + 1, xi - H:xi + H + 1]
        r = np.hypot(*np.mgrid[-H:H + 1, -H:H + 1])
        if B[r <= cfg["core_mask_radius_px"]].any():
            return np.nan
        if subtract_ls and self.zp is not None:
            near = np.flatnonzero(np.hypot(self.cx - x, self.cy - y) < cfg["ls_subtract_radius_arcsec"] / PIX)
            for k in near:
                f = self.cflux[k]
                if not np.isfinite(f) or f <= 0:
                    continue
                cnt = f * 10 ** (0.4 * (self.zp - 22.5))
                D -= cnt * self.psf.evaluate(xx, yy, flux=1.0, x_0=self.cx[k], y_0=self.cy[k])
        w = (~B) & (r <= H)
        A = np.c_[P[w], np.ones(w.sum())]
        coef, *_ = np.linalg.lstsq(A, D[w], rcond=None)
        return float(coef[0])

    def calibrate(self, cfg):
        if self.psf is None:
            return None, None, 0
        ix = self.stars(cfg, *cfg["zp_star_mag_range"])
        if len(ix) < cfg["zp_min_stars"]:
            return None, None, len(ix)
        f = np.array([self.fit_flux(self.cx[k], self.cy[k], cfg, subtract_ls=False) for k in ix])
        m = 22.5 - 2.5 * np.log10(self.cflux[ix])
        ok = np.isfinite(f) & (f > 0)
        zp = m[ok] + 2.5 * np.log10(f[ok])
        for _ in range(5):
            med = np.median(zp)
            s = 1.4826 * np.median(np.abs(zp - med))
            zp = zp[np.abs(zp - med) < 3 * max(s, 0.01)]
        return float(np.median(zp)), float(1.4826 * np.median(np.abs(zp - np.median(zp))) / np.sqrt(len(zp))), int(len(zp))

    def to_nmgy(self, counts):
        return counts * 10 ** (-0.4 * (self.zp - 22.5))

    def blanks(self, cfg, rng, n):
        """Random positions away from LS sources (beyond the subtraction radius of bright ones) and masks."""
        from scipy.spatial import cKDTree
        m = 22.5 - 2.5 * np.log10(np.clip(self.cflux, 1e-9, None))
        bright = m < cfg["blank_avoid_bright_mag"]
        tb = cKDTree(np.c_[self.cx[bright], self.cy[bright]]) if bright.any() else None
        out = []
        H = cfg["fit_half_px"] + 4
        for _ in range(n * 20):
            x, y = rng.uniform(H, self.nx - H), rng.uniform(H, self.ny - H)
            if tb is not None and tb.query([x, y])[0] < cfg["blank_avoid_bright_arcsec"] / PIX:
                continue
            out.append((x, y))
            if len(out) == n:
                break
        return out


def measure_exposure(t, ccd, cfg, rng):
    x, y = ccd.sky2pix(t["radec_deg"][0], t["radec_deg"][1])
    x, y = float(x), float(y)
    rec = dict(ext=ccd.ext, x=float(x), y=float(y), ngaia=ccd.ngaia, gaia_shift_mas=[ccd.dx * 3.6e6 * np.cos(np.radians(t["radec_deg"][1])), ccd.dy * 3.6e6],
               nstar_psf=ccd.nstar, zp=ccd.zp, zp_err=ccd.zp_scatter, nstar_zp=ccd.nzp, hdr_zp=ccd.hdr_zp,
               hdr_fwhm_arcsec=(ccd.hdr_fwhm or np.nan) * PIX)
    if ccd.zp is None:
        rec["status"] = "no calibration"
        return rec
    fc = ccd.fit_flux(x, y, cfg)
    if not np.isfinite(fc):
        rec["status"] = "masked or off-chip"
        return rec
    # blanks: empirical noise and bias of the identical measurement
    bl = np.array([ccd.fit_flux(bx, by, cfg) for bx, by in ccd.blanks(cfg, rng, cfg["n_blanks"])])
    bl = bl[np.isfinite(bl)]
    med = float(np.median(bl))
    sig = float(1.4826 * np.median(np.abs(bl - med)))
    # injections: unit-scaled PSF of a known flux at blank positions, measured at offsets drawn from the target cov
    fin = 10 ** (-0.4 * (cfg["inject_mag"] - ccd.zp))
    cov = np.array(t["cov_en_arcsec2"]) / PIX ** 2
    ratios0, ratios = [], []
    H = cfg["fit_half_px"] + 8
    for bx, by in ccd.blanks(cfg, rng, cfg["n_inject"]):
        img = ccd.img.copy()
        xi, yi, P = ccd.model(bx, by, H)
        if not (H < xi < ccd.nx - H - 1 and H < yi < ccd.ny - H - 1):
            continue
        img[yi - H:yi + H + 1, xi - H:xi + H + 1] += fin * P
        f0 = ccd.fit_flux(bx, by, cfg, img=img)
        de, dn = rng.multivariate_normal([0, 0], cov)
        # sky E/N -> pixel offset via the local WCS
        r0, d0 = ccd.w.all_pix2world(bx, by, 0)
        px, py = ccd.w.all_world2pix(r0 + de * PIX / 3600 / np.cos(np.radians(d0)), d0 + dn * PIX / 3600, 0)
        f1 = ccd.fit_flux(float(px), float(py), cfg, img=img)
        b0 = ccd.fit_flux(bx, by, cfg)
        b1 = ccd.fit_flux(float(px), float(py), cfg)
        if np.isfinite([f0, f1, b0, b1]).all():
            ratios0.append((f0 - b0) / fin)
            ratios.append((f1 - b1) / fin)
    rec.update(status="ok", flux_counts=fc, flux=ccd.to_nmgy(fc), blank_median=ccd.to_nmgy(med),
               sigma=ccd.to_nmgy(sig), n_blanks=int(len(bl)),
               inject_ratio_at_true=float(np.mean(ratios0)) if ratios0 else None,
               inject_ratio_offset=float(np.mean(ratios)) if ratios else None,
               inject_ratio_offset_sem=float(np.std(ratios) / np.sqrt(len(ratios))) if ratios else None,
               n_inject=len(ratios))
    near = np.hypot(ccd.cx - x, ccd.cy - y) * PIX
    k = near < cfg["ls_flag_radius_arcsec"]
    rec["ls_neighbours"] = [dict(sep_arcsec=float(near[j]), mag=float(22.5 - 2.5 * np.log10(max(ccd.cflux[j], 1e-9))),
                                 psf=bool(ccd.cat["psf"][j])) for j in np.flatnonzero(k)]
    rec["flag_extended_neighbour"] = any((not n["psf"]) and n["sep_arcsec"] < cfg["ls_flag_radius_arcsec"]
                                         and n["mag"] < cfg["ls_flag_mag"] for n in rec["ls_neighbours"])
    rec["star_check"] = star_check(ccd, cfg)
    return rec


def star_check(ccd, cfg):
    """Validation: the fixed-position PSF flux of faint LS point sources against their catalogue flux."""
    ix = ccd.stars(cfg, *cfg["check_star_mag_range"])
    if len(ix) < 5:
        return None
    f = np.array([ccd.fit_flux(ccd.cx[k], ccd.cy[k], cfg, subtract_ls=False) for k in ix])
    ok = np.isfinite(f)
    rat = ccd.to_nmgy(f[ok]) / ccd.cflux[ix][ok]
    return dict(n=int(ok.sum()), median_ratio=float(np.median(rat)),
                median_dmag=float(-2.5 * np.log10(np.median(rat))) if np.median(rat) > 0 else None)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--targets", type=Path, required=True)
    p.add_argument("--pixels", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", default=None, help="comma-separated exposure keys")
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())["forced"]
    T = json.loads(a.targets.read_text())["targets"]
    if a.only:
        T = [t for t in T if t["exposure"] in a.only.split(",")]
    lscat = LSCat(a.work)
    done = json.loads(a.out.read_text()) if a.out.exists() else {}
    for t in T:
        if t["exposure"] in done:
            continue
        img = a.pixels / f"img_{t['md5']}.fits"
        dq = a.pixels / f"dq_{t['dq_md5']}.fits" if t.get("dq_md5") else None
        epoch = 2000 + (np.datetime64(t["utc"].rstrip("Z")).astype("datetime64[s]").astype(float) / 86400 + 2440587.5 - 2451545.0) / 365.25
        rng = np.random.default_rng(cfg["seed"] + int(t["exposure"][4:10]) + int(t["exposure"][11:17]))
        recs = []
        with fits.open(img) as hl:
            exts = [h.name for h in hl[1:]]
        for ext in exts:
            w = WCS(fits.getheader(img, ext))
            x, y = w.all_world2pix(*t["radec_deg"], 0)
            if not (-30 < x < 2046 + 30 and -30 < y < 4094 + 30):
                continue
            ccd = CCD(img, dq, ext, t["band"], epoch, cfg, lscat, a.work)
            recs.append(measure_exposure(t, ccd, cfg, rng))
        done[t["exposure"]] = dict(target={k: t[k] for k in ("exposure", "season", "band", "utc", "radec_deg", "cov_en_arcsec2")},
                                   ccds=recs)
        a.out.write_text(json.dumps(done, indent=1, default=float) + "\n")
        for r in recs:
            print(t["exposure"], t["band"], r.get("ext"), r.get("status"),
                  "flux %.3f +- %.3f" % (r["flux"], r["sigma"]) if r.get("status") == "ok" else "", "zp", r.get("zp"),
                  "star", (r.get("star_check") or {}).get("median_dmag"), flush=True)


if __name__ == "__main__":
    main()
