#!/usr/bin/env python3
"""Make display stamps of P1-574 from the Euclid DR1 VIS stacks, for the website.

Display only: no measurement is made. It reuses the archived page-asset code
(archive/euclid-ees/pipeline/23_page1.py, function `stamps`, and the helpers it calls
in common.py and 13_page_assets.py) with the same settings as the original page:
9.1" stamps (half-width 45 px) centred on the track's mean position, one common
stretch for all epochs so the stamps can be blinked.

The archived scripts are never run in place. They are copied to a temporary
directory whose `data/` is a symlink to the archived data (read only), so nothing
is written under archive/. Outputs:

  site/img/p1574/euclid_<k>.png       one stamp per Phase 1 stack epoch
  site/img/p1574/euclid_context.png   a 20" stamp of the first epoch, same stretch rules
  site/data/p1574_euclid.json         epochs, marker positions, compass, provenance

Needs network access to nasa-irsa-euclid-dr1.s3.amazonaws.com (HTTP range requests).
Usage: python3 tools/make_p1574_stamps.py
"""
import importlib
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ARCH = ROOT / "archive" / "euclid-ees"
OUT_IMG = ROOT / "site" / "img" / "p1574"
OUT_JSON = ROOT / "site" / "data" / "p1574_euclid.json"
NAME = "P1-574"


def main():
    tmp = Path(tempfile.mkdtemp(prefix="p1574-stamps-"))
    pipe = tmp / "pipeline"
    pipe.mkdir()
    for f in ("common.py", "13_page_assets.py"):
        shutil.copy(ARCH / "pipeline" / f, pipe / f)
    (tmp / "data").symlink_to(ARCH / "data", target_is_directory=True)
    (tmp / "img").mkdir()
    sys.path.insert(0, str(pipe))
    os.chdir(pipe)

    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    common = importlib.import_module("common")
    PA = importlib.import_module("13_page_assets")

    tracks = json.loads((ARCH / "data" / "phase1_tracks.json").read_text())["tracks"]
    t = next(x for x in tracks if x["name"] == NAME)
    ep = sorted(t["dets"], key=lambda d: d["jd"])
    ra_m = float(np.mean([d["ra"] for d in ep]))
    de_m = float(np.mean([d["dec"] for d in ep]))

    def cut(d, half):
        r = common.stack_cutout(d["obs"], ra_m, de_m, half=half)
        if r is None or r[0].shape != (2 * half + 1, 2 * half + 1):
            return None
        img, x0, y0, hdr, _, _ = r
        w = WCS(fits.Header.fromstring(hdr))
        px, py = w.all_world2pix(d["ra"], d["dec"], 0)
        return img, round(float(px) - x0, 2), round(float(py) - y0, 2)

    OUT_IMG.mkdir(parents=True, exist_ok=True)
    half = 45                                   # as in 23_page1.py
    cuts = [cut(d, half) for d in ep]
    good = [c[0] for c in cuts if c is not None]
    allv = np.concatenate([c.ravel() for c in good])
    med = np.median(allv)
    sig = 1.4826 * np.median(np.abs(allv - med))
    lo, hi = med - 2 * sig, med + 25 * sig      # as in 23_page1.py
    epochs = []
    for k, (d, c) in enumerate(zip(ep, cuts)):
        if c is None:
            continue
        fn = f"euclid_{k}.png"
        PA.to_png(c[0][::-1], lo, hi, str(OUT_IMG / fn), scale=4)
        epochs.append(dict(obs=d["obs"], jd=d["jd"], mag=d["mag"], snr=d.get("snr"),
                           px=c[1], py=c[2], img=f"img/p1574/{fn}"))

    ctx_half = 100                              # 20.1" context of the first epoch
    c = cut(ep[0], ctx_half)
    context = None
    if c is not None:
        PA.to_png(c[0][::-1], lo, hi, str(OUT_IMG / "euclid_context.png"), scale=2)
        context = dict(obs=ep[0]["obs"], img="img/p1574/euclid_context.png", stamp_px=2 * ctx_half + 1,
                       px=c[1], py=c[2])

    meta = dict(
        name=NAME, stamp_px=2 * half + 1, pixel_arcsec=0.1, epochs=epochs, context=context,
        compass=PA.compass(ep[0]["obs"]),
        mean_position_deg=[ra_m, de_m],
        source="Euclid DR1 VIS stacks (STK), nasa-irsa-euclid-dr1.s3.amazonaws.com; track from "
               "archive/euclid-ees/data/phase1_tracks.json; code: archived 23_page1.py stamps() settings, "
               "run by tools/make_p1574_stamps.py. Display only; no measurement.",
    )
    OUT_JSON.write_text(json.dumps(meta, indent=1))
    shutil.rmtree(tmp, ignore_errors=True)
    print(f"{len(epochs)} epoch stamps written to {OUT_IMG}")


if __name__ == "__main__":
    main()
