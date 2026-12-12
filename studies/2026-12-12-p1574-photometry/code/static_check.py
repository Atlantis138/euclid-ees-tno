"""Static-sky control: the same fixed-position measurement (with LS DR10 subtraction) at each DES target position
in every other downloaded DECam CCD that covers that sky position on a different night (P1-574 elsewhere).
A significant mean flux would indicate an uncatalogued static source contributing to the DES measurement.

usage: python3 static_check.py --config config/config.json --targets results/positions_des.json \
           --pixels $WORK/r3des $WORK/decam_ref --work $WORK/phot --out results/static_check.json
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).parent))
import forced as F

REPO = Path(__file__).resolve().parents[3]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--targets", type=Path, required=True)
    p.add_argument("--pixels", type=Path, nargs="+", required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())["forced"]
    T = [t for t in json.loads(a.targets.read_text())["targets"]]
    # exposure metadata (band, date) for all downloaded files
    meta = {}
    for e in json.loads((REPO / "archive/euclid-ees/review574/results/r3_des_exposures.json").read_text())["exposures"]:
        meta[e["md5"]] = (e["band"], e["utc"][:10], e["dq_md5"], e["tdb"])
    ref = REPO / "studies/2026-12-12-p1574-photometry/results/positions_ref.json"
    for e in json.loads(ref.read_text())["targets"]:
        meta[e["md5"]] = (e["band"], e["utc"][:10], e["dq_md5"], None)
    files = [f for d in a.pixels for f in sorted(Path(d).glob("img_*.fits"))]
    lscat = F.LSCat(a.work)
    rng = np.random.default_rng(cfg["seed"] + 7)
    cache = {}
    out = {}
    for t in T:
        ra, dec = t["radec_deg"]
        recs = []
        for f in files:
            md5 = f.stem.split("_", 1)[1]
            if md5 not in meta:
                continue
            band, day, dqm, _ = meta[md5]
            if day == t["utc"][:10] or band != t["band"]:
                continue
            for h in fits.open(f)[1:]:
                x, y = WCS(h.header).all_world2pix(ra, dec, 0)
                if not (20 < x < h.header["NAXIS1"] - 20 and 20 < y < h.header["NAXIS2"] - 20):
                    continue
                key = (str(f), h.name)
                if key not in cache:
                    dq = f.parent / f"dq_{dqm}.fits" if dqm else None
                    year = 2000 + int(day[:4]) - 2000 + 0.5
                    cache[key] = F.CCD(f, dq, h.name, band, year, cfg, lscat, a.work)
                c = cache[key]
                if c.zp is None:
                    continue
                xx, yy = c.sky2pix(ra, dec)
                fc = c.fit_flux(float(xx), float(yy), cfg)
                if not np.isfinite(fc):
                    continue
                bl = np.array([c.fit_flux(bx, by, cfg) for bx, by in c.blanks(cfg, rng, 150)])
                bl = bl[np.isfinite(bl)]
                med = float(np.median(bl)); sig = float(1.4826 * np.median(np.abs(bl - med)))
                recs.append(dict(file=f.name, ext=h.name, date=day, flux=c.to_nmgy(fc - med), sigma=c.to_nmgy(sig)))
        if recs:
            fl = np.array([r["flux"] for r in recs]); s = np.array([r["sigma"] for r in recs])
            w = 1 / s ** 2
            m = float(np.sum(w * fl) / np.sum(w)); sm = float(1 / np.sqrt(np.sum(w)))
        else:
            m = sm = None
        out[t["exposure"]] = dict(band=t["band"], date=t["utc"][:10], n=len(recs), static_mean_nmgy=m, static_sigma_nmgy=sm, measurements=recs)
        print(t["exposure"], t["band"], "n", len(recs), "static %s" % (f"{m:.3f} +- {sm:.3f}" if m is not None else "-"), flush=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
