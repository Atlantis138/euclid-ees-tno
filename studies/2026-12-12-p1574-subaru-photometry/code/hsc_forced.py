"""Fixed-position forced PSF photometry of P1-574 on HSCLA la2020 CORR frames (Subaru HSC r2, 2020-10-14..17).

Reuses the DES study's CCD machinery (`studies/2026-12-12-p1574-photometry/code/forced.py`) with an HSC reader:
- image, mask and variance planes of the CORR file; pixels flagged BAD/SAT/CR/INTRP/EDGE/NO_DATA/SUSPECT/
  CROSSTALK/UNMASKEDNAN are excluded; residual background removed with SEP (mesh of the same angular size as DES);
- WCS refined by the median Gaia DR3 offset; empirical PSF (photutils ePSF) from Legacy Surveys DR10 point sources;
- per visit, instrumental PSF-fit fluxes (counts) of LS DR10 point sources are stored with their LS r and g-r, so
  that `hsc_combine.py` can fit the HSC r2 -> DECam r zero point and colour term on the night's pooled stars;
- target: PSF amplitude + constant at the FIXED predicted position (mid-exposure), LS neighbours subtracted
  (method A, the DES method);
- method B (static-sky subtraction): the same fit at the target's position of visit k is made in every visit of the
  night; the median over visits >= `template_min_sep_min` from visit k (target absent there) is subtracted;
- empirical noise from blank positions (method A: per visit; method B: fixed sky blanks measured in every visit and
  differenced the same way); flux loss from the position uncertainty by injection.

Outputs counts; calibration to nanomaggies happens in hsc_combine.py.

usage: python3 hsc_forced.py --config config/config.json --index results/hscla_index.json --phot $WORK/phot \
           --kernel de440s.bsp --pixels $WORK/hscla/corr --out results/forced_hsc.json [--dev]
--dev measures stars, blanks and injections only (no target flux), for development before the config is frozen.
"""
import argparse, json, sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "2026-12-12-p1574-photometry" / "code"))
import forced  # noqa: E402

PIX = 0.168
forced.PIX = PIX
BADBITS = ("BAD", "SAT", "CR", "INTRP", "EDGE", "NO_DATA", "SUSPECT", "CROSSTALK", "UNMASKEDNAN")


class HSCCCD(forced.CCD):
    def __init__(self, path, epoch, cfg, lscat, work):
        import sep
        from scipy.spatial import cKDTree
        with fits.open(path) as hl:
            im, mk = hl[1], hl[2]
            d = np.ascontiguousarray(im.data.astype(np.float32))
            flag = sum(1 << mk.header[f"MP_{k}"] for k in BADBITS if f"MP_{k}" in mk.header)
            bad = ((mk.data & flag) != 0) | ~np.isfinite(d)
            self.w = WCS(im.header)
            self.hdr = dict(hl[0].header)
        self.band = "r"
        self.ext = Path(path).stem
        d[bad] = 0
        mesh = int(round(cfg["bkg_mesh_arcsec"] / PIX))
        bkg = sep.Background(d, mask=bad, bw=mesh, bh=mesh)
        self.img = d - bkg.back()
        self.img[bad] = 0
        self.bad = bad
        ny, nx = d.shape
        self.nx, self.ny = nx, ny
        self.hdr_zp, self.hdr_fwhm = None, None
        rc, dc = self.w.all_pix2world(nx / 2, ny / 2, 0)
        corner = self.w.all_pix2world([0, nx, 0, nx], [0, 0, ny, ny], 0)
        self.box = (min(corner[0]) - 0.01, max(corner[0]) + 0.01, min(corner[1]) - 0.01, max(corner[1]) + 0.01)
        sep.set_extract_pixstack(2_000_000)
        obj = sep.extract(self.img, 8, err=bkg.globalrms, mask=bad, minarea=10)
        G = forced.gaia(work, round(float(rc), 3), round(float(dc), 3), 0.12, epoch)
        ora, ode = self.w.all_pix2world(obj["x"], obj["y"], 0)
        self.dx = self.dy = 0.0
        self.ngaia = 0
        if len(G) > 3 and len(obj) > 3:
            cd = np.cos(np.radians(float(dc)))
            dd, ii = cKDTree(np.c_[G[:, 0] * cd, G[:, 1]]).query(np.c_[ora * cd, ode], distance_upper_bound=1.0 / 3600)
            m = np.isfinite(dd)
            self.ngaia = int(m.sum())
            if self.ngaia >= 5:
                self.dx = float(np.median(G[ii[m], 0] - ora[m]))
                self.dy = float(np.median(G[ii[m], 1] - ode[m]))
        self.cat = lscat.box(*self.box)
        x, y = self.sky2pix(self.cat["ra"], self.cat["dec"])
        on = (x > -20) & (x < nx + 20) & (y > -20) & (y < ny + 20)
        self.cat = {k: v[on] for k, v in self.cat.items()}
        self.cx, self.cy = x[on], y[on]
        self.cflux = self.cat["r"]
        self.psf, self.nstar = self.build_psf(cfg)
        # provisional zero point (LS r, no colour term) used only to scale LS neighbour subtraction and injections
        self.zp, self.zp_scatter, self.nzp = self.calibrate(cfg)

    def sky2pix(self, ra, dec):
        # quiet=True: sources far outside the CCD (SIP divergence) must not abort; they are cut by the bounds checks
        x, y = self.w.all_world2pix(np.asarray(ra) - self.dx, np.asarray(dec) - self.dy, 0, quiet=True)
        return x, y

    def star_table(self, cfg):
        """Instrumental PSF-fit counts of LS point sources in the calibration range, with LS r and g-r."""
        ix = self.stars(cfg, *cfg["zp_star_mag_range"])
        f = np.array([self.fit_flux(self.cx[k], self.cy[k], cfg, subtract_ls=False) for k in ix])
        r = 22.5 - 2.5 * np.log10(np.clip(self.cat["r"][ix], 1e-9, None))
        g = 22.5 - 2.5 * np.log10(np.clip(self.cat["g"][ix], 1e-9, None))
        ok = np.isfinite(f) & (f > 0) & (self.cat["g"][ix] > 0)
        return dict(ra=self.cat["ra"][ix][ok].tolist(), dec=self.cat["dec"][ix][ok].tolist(),
                    x=self.cx[ix][ok].tolist(), y=self.cy[ix][ok].tolist(), r=r[ok].tolist(),
                    gr=(g - r)[ok].tolist(), counts=f[ok].tolist())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--index", type=Path, required=True)
    p.add_argument("--phot", type=Path, required=True)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--pixels", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--dev", action="store_true")
    p.add_argument("--nights", default=None, help="comma-separated HSCLA directories (e.g. 03209)")
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())["forced"]
    idx = json.loads(a.index.read_text())
    sys.path.insert(0, str(a.phot / "subaru/validation/code"))
    import frozen
    state = json.loads((a.phot / "nodes_state.json").read_text())
    lscat = forced.LSCat(a.phot)
    V = [r for r in idx["visits"] if r["hits"]]
    if a.nights:
        V = [r for r in V if r["dir"] in a.nights.split(",")]
    out = json.loads(a.out.read_text()) if a.out.exists() else {}
    for night in sorted(set(r["dir"] for r in V)):
        if night in out and out[night].get("complete"):
            continue
        vs = [r for r in V if r["dir"] == night]
        # mid-exposure times: HSC DATE-AVG in TAI (AGENTS.md), converted to UTC
        mid = []
        for r in vs:
            h0 = fits.getheader(a.pixels / f"CORR-{r['visit']:07d}-{r['hits'][0]['ccd']}.fits", 0)
            mid.append(Time(h0["DATE-AVG"], scale=h0["TIMESYS"].strip().lower()).utc)
        mid = Time(mid)
        pos, cov, _ = frozen.project(state, a.kernel, mid, "subaru", alternatives=False)
        rng = np.random.default_rng(cfg["seed"] + int(night))
        ccds = []
        for r, t in zip(vs, mid):
            path = a.pixels / f"CORR-{r['visit']:07d}-{r['hits'][0]['ccd']}.fits"
            ccds.append(HSCCCD(path, t.decimalyear, cfg, lscat, a.phot))
            print(night, r["visit"], "psf stars", ccds[-1].nstar, "zp", ccds[-1].zp, "gaia", ccds[-1].ngaia, flush=True)
        # fixed sky blanks for the night, drawn on the first CCD, kept where all CCDs cover them
        c0 = ccds[0]
        bxy = c0.blanks(cfg, rng, cfg["n_blanks"])
        bra, bde = c0.w.all_pix2world(np.array(bxy)[:, 0], np.array(bxy)[:, 1], 0)
        bra, bde = bra + c0.dx, bde + c0.dy
        recs = []
        blankF = np.full((len(ccds), len(bra)), np.nan)   # method A blanks (LS neighbours subtracted)
        blankFB = np.full((len(ccds), len(bra)), np.nan)  # method B blanks (no subtraction; static sky cancels)
        targF = np.full((len(ccds), len(ccds)), np.nan)  # [visit measured, target position of visit k]
        for j, (r, c) in enumerate(zip(vs, ccds)):
            if c.psf is None or c.zp is None:
                recs.append(dict(visit=r["visit"], utc=mid[j].isot, ccd=r["hits"][0]["ccd"], nstar_psf=c.nstar,
                                 status="no calibration", stars=None))
                continue
            bx, by = c.sky2pix(bra, bde)
            blankF[j] = [c.fit_flux(float(x), float(y), cfg) for x, y in zip(bx, by)]
            blankFB[j] = [c.fit_flux(float(x), float(y), cfg, subtract_ls=False) for x, y in zip(bx, by)]
            rec = dict(visit=r["visit"], utc=mid[j].isot, ccd=r["hits"][0]["ccd"], radec_deg=pos[j].tolist(),
                       cov_en_arcsec2=np.asarray(cov[j]).tolist(), nstar_psf=c.nstar, zp_provisional=c.zp,
                       ngaia=c.ngaia, gaia_shift_mas=[c.dx * 3.6e6 * np.cos(np.radians(pos[j][1])), c.dy * 3.6e6],
                       stars=c.star_table(cfg) if c.psf is not None else None)
            if c.zp is None:
                rec["status"] = "no calibration"
                recs.append(rec)
                continue
            # injections (method A geometry): flux loss from the position covariance
            fin = 10 ** (-0.4 * (cfg["inject_mag"] - c.zp))
            cv = np.asarray(cov[j]) / PIX ** 2
            r0s, r1s = [], []
            H = cfg["fit_half_px"] + 8
            for ix, iy in c.blanks(cfg, rng, cfg["n_inject"]):
                img = c.img.copy()
                xi, yi, P = c.model(ix, iy, H)
                if not (H < xi < c.nx - H - 1 and H < yi < c.ny - H - 1):
                    continue
                img[yi - H:yi + H + 1, xi - H:xi + H + 1] += fin * P
                de, dn = rng.multivariate_normal([0, 0], cv)
                rr, dd = c.w.all_pix2world(ix, iy, 0)
                px, py = c.w.all_world2pix(rr + de * PIX / 3600 / np.cos(np.radians(dd)), dd + dn * PIX / 3600, 0)
                f0, f1 = c.fit_flux(ix, iy, cfg, img=img), c.fit_flux(float(px), float(py), cfg, img=img)
                b0, b1 = c.fit_flux(ix, iy, cfg), c.fit_flux(float(px), float(py), cfg)
                if np.isfinite([f0, f1, b0, b1]).all():
                    r0s.append((f0 - b0) / fin)
                    r1s.append((f1 - b1) / fin)
            rec.update(inject_ratio_at_true=float(np.mean(r0s)), inject_ratio_offset=float(np.mean(r1s)),
                       inject_ratio_offset_sem=float(np.std(r1s) / np.sqrt(len(r1s))), n_inject=len(r1s))
            bl = blankF[j][np.isfinite(blankF[j])]
            rec.update(blank_median_counts=float(np.median(bl)), sigma_counts=float(1.4826 * np.median(np.abs(bl - np.median(bl)))),
                       n_blanks=int(len(bl)), star_check=forced.star_check(c, cfg))
            if not a.dev:
                for k in range(len(ccds)):
                    x, y = c.sky2pix(*pos[k])
                    targF[j, k] = c.fit_flux(float(x), float(y), cfg, subtract_ls=False)
                x, y = c.sky2pix(*pos[j])
                rec["x"], rec["y"] = float(x), float(y)
                rec["flux_counts_A"] = c.fit_flux(float(x), float(y), cfg)
                near = np.hypot(c.cx - x, c.cy - y) * PIX
                rec["ls_neighbours"] = [dict(sep_arcsec=float(near[q]), mag=float(22.5 - 2.5 * np.log10(max(c.cflux[q], 1e-9))),
                                             psf=bool(c.cat["psf"][q])) for q in np.flatnonzero(near < cfg["ls_flag_radius_arcsec"])]
            rec["status"] = "ok"
            recs.append(rec)
        # method B: static-sky subtraction using visits >= template_min_sep_min away
        tmin = np.array([t.mjd for t in mid]) * 1440
        for j, rec in enumerate(recs):
            far = np.flatnonzero(np.abs(tmin - tmin[j]) >= cfg["template_min_sep_min"])
            rec["n_template"] = int(len(far))
            far = far[[ccds[v].zp is not None for v in far]] if len(far) else far
            rec["n_template"] = int(len(far))
            if rec.get("status") != "ok" or len(far) < cfg["template_min_visits"]:
                continue
            # blanks for method B, differenced identically (template visits may have different zp: scale to visit j)
            sc = np.array([10 ** (0.4 * (ccds[j].zp - (ccds[v].zp if ccds[v].zp is not None else np.nan))) for v in far])
            bB = blankFB[j] - np.nanmedian(blankFB[far] * sc[:, None], axis=0)
            bB = bB[np.isfinite(bB)]
            rec.update(blank_median_counts_B=float(np.median(bB)), sigma_counts_B=float(1.4826 * np.median(np.abs(bB - np.median(bB)))),
                       n_blanks_B=int(len(bB)))
            if not a.dev:
                tpl = targF[far, j] * sc
                rec["flux_counts_B"] = float(targF[j, j] - np.nanmedian(tpl))
                rec["template_counts"] = float(np.nanmedian(tpl))
        out[night] = dict(complete=True, dev=a.dev, visits=recs)
        a.out.write_text(json.dumps(out, indent=1, default=float) + "\n")
        for rec in recs:
            print(night, rec["visit"], rec["status"], "sigA %.1f" % rec.get("sigma_counts", np.nan), "sigB %.1f" % rec.get("sigma_counts_B", np.nan),
                  "nstars", len((rec.get("stars") or {}).get("r", [])), "check", (rec.get("star_check") or {}).get("median_dmag"),
                  "inj", rec.get("inject_ratio_offset"), flush=True)


if __name__ == "__main__":
    main()
