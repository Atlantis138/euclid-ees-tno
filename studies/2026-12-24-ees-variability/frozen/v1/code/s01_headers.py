"""Fetch every quadrant SCI header of the 593 long exposures. Restartable, one JSON per exposure.

usage: python s01_headers.py --work WORK [--workers 32]
Output: WORK/headers/<visit>_<dither>.json   (primary keywords + 144 quadrant headers)
"""
import argparse
import csv
import json
import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from astropy.io import fits

from ees_net import HS, NX, NY, offset, readpart, url_of

PKG = Path(__file__).resolve().parents[1] / "input_package"
KEYS = ("EXTNAME CCDID QUADID CRVAL1 CRVAL2 CRPIX1 CRPIX2 CD1_1 CD1_2 CD2_1 CD2_2 GAIN RDNOISE SATURATE GAINCORR "
        "LSFCORR COSMICPC AVGRESID NUMBRMS STDCRMS PTG_RECD MAGZEROP PHOTIRMS APERCORR FLXSCALE EXPTIME MJD-OBS TIMESYS "
        "RADESYS CTYPE1 CTYPE2 EXPDUR2").split() + [f"PV{a}_{b}" for a in (1, 2) for b in range(11)]
PRIM = ("TIMESYS EXPTIME MJD-OBS DATE-OBS DATE-END RA DEC PA OBS_ID DITHOBS SEQID POS_X POS_Y POS_Z VEL_X VEL_Y VEL_Z "
        "MAGZEROP PHOT_ERR PHOTIRMS APERCORR APCORRMS FLXSCALE SOFTVERS DATASETR SAA ALPHA BETA").split()


def grab(h, keys):
    return {k: h[k] for k in keys if k in h}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--shard", default="0/1", help="i/n: process every n-th exposure only")
    a = ap.parse_args()
    out = a.work / "headers"
    out.mkdir(parents=True, exist_ok=True)
    inv = json.load(open(PKG / "data/inv.json"))
    fr = [(v, int(f["seq"]) + 1, f) for v, ff in sorted(inv.items()) for f in ff]
    si, sn = map(int, a.shard.split("/"))
    fr = fr[si::sn]
    t0 = time.time()

    def one(args):
        url, q = args
        raw, tag = readpart(url, offset(q, 0), HS)
        h = fits.Header.fromstring(raw.decode("ascii"))
        assert h["EXTNAME"].endswith(".SCI") and h["NAXIS1"] == NX and h["NAXIS2"] == NY and h["BITPIX"] == -32
        assert h.get("BSCALE", 1) == 1 and h.get("BZERO", 0) == 0
        return grab(h, KEYS), tag

    with ThreadPoolExecutor(a.workers) as pool:
        for i, (v, d, f) in enumerate(fr, 1):
            p = out / f"{v}_{d}.json"
            if p.exists():
                continue
            url = url_of(v, f["file"])
            raw, tag = readpart(url, 0, 17280)
            ph = fits.Header.fromstring(raw.decode("ascii"))
            quads = list(pool.map(one, [(url, q) for q in range(1, 145)]))
            assert all(t == tag for _, t in quads)
            rec = dict(visit=v, dither=d, file=f["file"], etag=tag, primary=grab(ph, PRIM), quads=[q for q, _ in quads])
            tmp = p.with_suffix(".tmp")
            tmp.write_text(json.dumps(rec))
            os.replace(tmp, p)
            if i % 25 == 0:
                print(i, "/", len(fr), round(time.time() - t0, 1), "s", flush=True)
    print("done", len(list(out.glob("*.json"))))


if __name__ == "__main__":
    main()
