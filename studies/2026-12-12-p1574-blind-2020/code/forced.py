"""Post-hoc forced shift-and-stack at a predicted track, with blank positions for calibration.

Usage: forced.py TILE NIGHT RA DEC JD vE vN [--label L]
The track (RA, DEC at JD, rates in arcsec/h) is evaluated at each visit of NIGHT in TILE. The same stack is
computed at 300 blank positions (same velocity, >= 10 arcsec from the track, seed 1) to give an empirical p-value.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time
from scipy.ndimage import gaussian_filter

sys.path.insert(0, str(Path(__file__).resolve().parent))
import search as s  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    for k in ("tile", "night"):
        p.add_argument(k)
    for k in ("ra", "dec", "jd", "vE", "vN"):
        p.add_argument(k, type=float)
    p.add_argument("--label", default="")
    p.add_argument("--work", type=Path, default=Path("/tmp/euclid-ees-tno-work/blind2020"))
    a = p.parse_args()
    d = a.work / a.tile
    rec = json.loads((d / "download.json").read_text())
    sa = s.archived_seeing()
    visits, wc = s.load_tile(d, rec, sa, float(np.median(list(sa.values()))))
    M = s.en_to_pix(wc)
    cube = np.array([s.psf_match(v) for v in visits])
    day = np.array([v["utc"][:10] for v in visits])
    jd = np.array([Time(v["utc"]).jd for v in visits])
    ix = np.flatnonzero(day == a.night)
    other = cube[day != a.night]
    tmpl = np.nanmedian(other, axis=0)
    tmpl[np.isfinite(other).sum(0) < s.SEL["min_template_visits"]] = np.nan
    diff = cube[ix] - tmpl[None]
    filt = np.array([gaussian_filter(np.nan_to_num(x), s.SIG_PX) * 4 * np.pi * s.SIG_PX ** 2 for x in diff])
    filt[~np.isfinite(diff)] = np.nan
    sig = np.array([s.robust_sigma(f) for f in filt])
    ny, nx = filt.shape[1:]
    x0, y0 = map(float, wc.world_to_pixel_values(a.ra, a.dec))

    def stack(xs, ys):
        num = den = 0.
        n = 0
        for k, i in enumerate(ix):
            dx, dy = M @ (np.array([a.vE, a.vN]) * (jd[i] - a.jd) * 24)
            x, y = int(round(xs + dx)), int(round(ys + dy))
            if 0 <= x < nx and 0 <= y < ny and np.isfinite(filt[k, y, x]):
                w = 1 / sig[k] ** 2
                num += w * filt[k, y, x]
                den += w
                n += 1
        return (num / np.sqrt(den) if den else np.nan), (num / den if den else np.nan), n

    snr, flux, n = stack(x0, y0)
    rng = np.random.default_rng(1)
    blanks = []
    while len(blanks) < 300:
        xb, yb = rng.uniform(0, nx), rng.uniform(0, ny)
        if np.hypot(xb - x0, yb - y0) * s.PX < 10:
            continue
        b, _, nb = stack(xb, yb)
        if nb >= s.CFG["tracklet"]["min_visits"] and np.isfinite(b):
            blanks.append(b)
    blanks = np.array(blanks)
    out = dict(label=a.label, tile=a.tile, night=a.night, track=dict(ra=a.ra, dec=a.dec, jd=a.jd, vE=a.vE, vN=a.vN),
               x=x0, y=y0, n_visits=int(n), snr=float(snr), mag=float(27 - 2.5 * np.log10(flux)) if flux > 0 else None,
               blank_n=len(blanks), blank_p95=float(np.percentile(blanks, 95)), blank_p99=float(np.percentile(blanks, 99)),
               p_empirical=float((1 + (blanks >= snr).sum()) / (1 + len(blanks))))
    print(json.dumps(out))
    outp = s.OUT / "posthoc_forced.json"
    prev = json.loads(outp.read_text()) if outp.exists() else []
    prev = [r for r in prev if not (r["label"] == a.label and r["night"] == a.night and r["tile"] == a.tile)]
    outp.write_text(json.dumps(prev + [out], indent=1) + "\n")


if __name__ == "__main__":
    main()
