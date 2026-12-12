"""Development check of forced.py on 2013 DES CCDs (P1-574 not detected in 2013) at dummy positions."""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
sys.path.insert(0, str(Path(__file__).parent))
import forced as F

p = argparse.ArgumentParser()
p.add_argument("--config", type=Path, required=True); p.add_argument("--pixels", type=Path, required=True)
p.add_argument("--work", type=Path, required=True); p.add_argument("--out", type=Path, required=True)
p.add_argument("--n", type=int, default=3)
a = p.parse_args()
cfg = json.loads(a.config.read_text())["forced"]
REPO = Path(__file__).resolve().parents[3]
E = [e for e in json.loads((REPO / "archive/euclid-ees/review574/results/r3_des_exposures.json").read_text())["exposures"] if e["season"] == "2013"]
lscat = F.LSCat(a.work)
rng = np.random.default_rng(1)
out = []
for e in E[:a.n]:
    img = a.pixels / f"img_{e['md5']}.fits"; dq = a.pixels / f"dq_{e['dq_md5']}.fits"
    ext = fits.open(img)[1].name
    t0 = time.time()
    ccd = F.CCD(img, dq, ext, e["band"], 2013.7, cfg, lscat, a.work)
    r0, d0 = ccd.w.all_pix2world(1000, 2000, 0)
    t = dict(radec_deg=[float(r0), float(d0)], cov_en_arcsec2=[[0.04, 0], [0, 0.0049]])
    rec = F.measure_exposure(t, ccd, cfg, rng)
    rec.pop("flux", None); rec.pop("flux_counts", None)   # dummy position: not of interest
    rec.update(file=e["file"], band=e["band"], seconds=time.time() - t0)
    print(json.dumps(rec, default=float)); out.append(rec)
a.out.write_text(json.dumps(out, indent=1, default=float))
