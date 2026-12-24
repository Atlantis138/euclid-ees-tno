"""Download full-width pixel strips (2048 columns x up to 401 rows) of SCI, RMS and FLG around each target.

Restartable: one compressed file per target x exposure, written atomically. Three exact range requests per
strip after verification of the RMS and FLG headers. SCI is stored as int16 in steps of 0.15 ADU
(quantisation adds < 0.02 % variance), RMS as uint16 in steps of 0.02 ADU, FLG unchanged.
Pixel statistics are not printed: the strips stay sealed until the protocol is frozen.

usage: python s03_strips.py --work WORK --cov results/coverage_geom.csv [--roles PILOT,...] [--shard i/n]
"""
import argparse
import csv
import json
import os
import time
import zlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits

from ees_net import HS, NX, NY, offset, readpart, url_of

HALF = 200
SQ, RQ = 0.15, 0.02
CLIP = 32700


def pack(a):
    a = np.ascontiguousarray(a)
    b = a.view("u1").reshape(-1, a.itemsize).T.tobytes()           # byte shuffle, then deflate
    return zlib.compress(b, 1)


def unpack(b, dtype, shape):
    dt = np.dtype(dtype)
    raw = np.frombuffer(zlib.decompress(b), "u1").reshape(dt.itemsize, -1).T
    return np.ascontiguousarray(raw).view(dt).reshape(shape)


def load_strip(path):
    """Return dict(sci, rms, flg, y0, quad, visit, dither, ...). Saturated or clipped pixels get flag bit 30."""
    with open(path, "rb") as f:
        n = int.from_bytes(f.read(4), "little")
        m = json.loads(f.read(n))
        blobs = [f.read(k) for k in m["len"]]
    sh = tuple(m["shape"])
    q = unpack(blobs[0], "<i2", sh)
    sci = q.astype("f4") * SQ + m["med"]
    rms = unpack(blobs[1], "<u2", sh).astype("f4") * RQ
    flg = unpack(blobs[2], "<i4", sh).astype("i8")
    flg[(np.abs(q) >= CLIP)] |= 1 << 30
    m.update(sci=sci, rms=rms, flg=flg)
    return m


def fetch(r, out):
    key = f"{r['target']}_{r['visit']}_{r['dither']}"
    p = out / r["target"] / f"{key}.strip"
    if p.exists():
        return dict(key=key, status="cached", bytes=0)
    try:
        q, y = int(r["quad"]), int(round(float(r["y0"])))
        lo, hi = max(0, y - HALF), min(NY, y + HALF + 1)
        url = url_of(r["visit"], r["vis_file"])
        planes, tags, nb = [], set(), 0
        for k, (nm, dt) in enumerate((("SCI", ">f4"), ("RMS", ">f4"), ("FLG", ">i4"))):
            raw, tag = readpart(url, offset(q, k), HS)
            h = fits.Header.fromstring(raw.decode("ascii"))
            assert h["EXTNAME"].endswith("." + nm) and h["BITPIX"] == (-32, -32, 32)[k] and h["NAXIS1"] == NX and h["NAXIS2"] == NY
            assert h.get("BSCALE", 1) == 1 and h.get("BZERO", 0) == 0
            ext = h["EXTNAME"].rsplit(".", 1)[0]
            tags.add(tag), tags.add(ext)
            b, tag = readpart(url, offset(q, k) + HS + lo * NX * 4, (hi - lo) * NX * 4)
            tags.add(tag)
            nb += len(b) + HS
            planes.append(np.frombuffer(b, dt).reshape(-1, NX))
        assert len(tags) == 2                                       # one ETag and one quadrant name
        sci, rms, flg = planes
        bad = ~np.isfinite(sci) | ~np.isfinite(rms)
        med = float(np.median(sci[~bad])) if (~bad).any() else 0.0
        qs = np.clip(np.round((np.where(bad, med, sci) - med) / SQ), -CLIP, CLIP).astype("<i2")
        qs[bad] = CLIP
        qr = np.clip(np.round(np.where(bad, 0, rms) / RQ), 0, 65535).astype("<u2")
        blobs = [pack(qs), pack(qr), pack(flg.astype("<i4"))]
        m = dict(key=key, visit=r["visit"], dither=int(r["dither"]), quad=q, y0=lo, med=med, shape=list(sci.shape),
                 url=url, etag=sorted(tags), len=[len(b) for b in blobs], n_nonfinite=int(bad.sum()))
        hb = json.dumps(m).encode()
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".part")
        with open(tmp, "wb") as f:
            f.write(len(hb).to_bytes(4, "little"))
            f.write(hb)
            for b in blobs:
                f.write(b)
        os.replace(tmp, p)
        return dict(key=key, status="saved", bytes=nb, size=p.stat().st_size)
    except Exception as e:                                          # noqa: BLE001  logged, retried on rerun
        return dict(key=key, status="error", bytes=0, reason=repr(e))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--cov", type=Path, required=True)
    ap.add_argument("--roles", default="PILOT")
    ap.add_argument("--targets", nargs="*")
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    R = [r for r in csv.DictReader(open(a.cov)) if r["geom_status"] in ("inside", "edge", "just_outside") and r["quad"] != "0"]
    R = [r for r in R if (r["target"] in a.targets if a.targets else r["role"] in a.roles.split(","))]
    i, n = map(int, a.shard.split("/"))
    names = sorted({r["target"] for r in R})[i::n]
    s = set(names)
    R = [r for r in R if r["target"] in s]
    out = a.work / "strips"
    (a.work / "log").mkdir(exist_ok=True, parents=True)
    log = open(a.work / "log" / f"strips_{time.time_ns()}.jsonl", "w")
    t0, c, nb, sz = time.time(), Counter(), 0, 0
    print(len(names), "targets", len(R), "strips", flush=True)
    with ThreadPoolExecutor(a.workers) as pool:
        for j, m in enumerate(pool.map(lambda r: fetch(r, out), R), 1):
            c[m["status"]] += 1
            nb += m["bytes"]
            sz += m.get("size", 0)
            log.write(json.dumps(m) + "\n")
            if j % 200 == 0 or j == len(R):
                log.flush()
                print(j, "/", len(R), f"{time.time()-t0:.0f} s {nb/1e9:.2f} GB in, {sz/1e9:.2f} GB kept", dict(c), flush=True)
    if c["error"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
