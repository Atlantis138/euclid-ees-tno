"""Retrieve authenticated HSCLA warp cutouts without logging credentials."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import tarfile

from astropy.io import fits
from astropy.time import Time
import requests

URL = "https://hscla.mtk.nao.ac.jp/das_cutout/la2020/cgi-bin/cutout"


def metadata(header):
    t = Time(header["DATE-AVG"], scale=header["TIMESYS"].lower())
    return dict(utc=t.utc.isot, mjd_utc=float(t.utc.mjd), tai=t.tai.isot,
                filter=header["FILTER"].strip(), exposure_s=float(header["EXPTIME"]),
                zp_ab=2.5*math.log10(header["FLUXMAG0"]),
                bore_ra_deg=float(header["BORE-RA"]), bore_dec_deg=float(header["BORE-DEC"]),
                airmass=header.get("BORE-AIRMASS"))


def unpack(stream, directory, dates, kind):
    seen = Counter()
    downloaded = 0
    with tarfile.open(fileobj=stream, mode="r|*") as archive:
        for member in archive:
            m = re.fullmatch(r"warp-(\d+)\.fits", Path(member.name).name)
            if not (member.isfile() and m):
                continue
            blob = archive.extractfile(member).read()
            header = fits.getheader(io.BytesIO(blob))
            row = metadata(header)
            seen[row["utc"][:10]] += 1
            if not any(row["utc"].startswith(day) for day in dates):
                continue
            visit = int(m[1])
            path = directory / f"warp-{visit}.fits"
            if not path.exists():
                hdus = fits.open(io.BytesIO(blob))
                shape = hdus[1].shape
                if len(shape) != 2 or len(hdus) < 3:
                    raise ValueError(f"Visit {visit} lacks image/mask planes")
                row.update(visit=visit, sha256=hashlib.sha256(blob).hexdigest(),
                           bytes=len(blob), width_px=shape[1], height_px=shape[0],
                           planes=[h.header.get("EXTTYPE", "") for h in hdus[1:]],
                           source=kind)
                tmp = path.with_suffix(".part")
                tmp.write_bytes(blob)
                tmp.replace(path)
                path.with_suffix(".json").write_text(json.dumps(row)+"\n")
            downloaded += 1
    return dict(received_per_utc_day=dict(seen), kept=downloaded)


def fetch(row, out, dates, variance):
    directory = out / row["tile"]
    directory.mkdir(parents=True, exist_ok=True)
    done = directory / "download.json"
    if done.exists():
        return
    auth = tuple(os.environ[k] for k in ("HSCLA_USERNAME", "HSCLA_PASSWORD"))
    q = dict(ra=f'{row["ra_deg"]}deg', dec=f'{row["dec_deg"]}deg',
             sw=f'{row["halfwidth_arcsec"]}arcsec', sh=f'{row["halfheight_arcsec"]}arcsec',
             type="warp", filter="HSC-R", rerun="la2020", image="true",
             mask="true", variance=str(variance).lower(), nodata="true")
    try:
        with requests.get(URL, params=q, auth=auth, allow_redirects=False,
                          timeout=(20, 150), stream=True) as r:
            ctype = r.headers.get("Content-Type", "")
            print(row["tile"], r.status_code, ctype, flush=True)
            if r.status_code != 200 or "tar" not in ctype:
                raise RuntimeError(f"HTTP {r.status_code} {ctype}")
            r.raw.decode_content = True
            record = unpack(r.raw, directory, dates, "HSCLA2020 DAS warp")
        done.write_text(json.dumps(dict(row, **record), indent=2)+"\n")
        print(row["tile"], record, flush=True)
    except (requests.RequestException, OSError, RuntimeError, tarfile.TarError) as exc:
        print(row["tile"], type(exc).__name__, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tiles", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--dates", nargs="+", default=["2020-10-14", "2020-10-15",
                                                 "2020-10-16", "2020-10-17", "2020-10-18"])
    p.add_argument("--variance", action="store_true")
    p.add_argument("--local-tar", type=Path)
    p.add_argument("--tile-prefix", default="")
    a = p.parse_args()
    with a.tiles.open() as f:
        rows = [r for r in csv.DictReader(f) if r["tile"].startswith(a.tile_prefix)]
    if a.local_tar:
        row, = rows
        directory = a.out / row["tile"]
        directory.mkdir(parents=True, exist_ok=True)
        with a.local_tar.open("rb") as f:
            record = unpack(f, directory, a.dates, "HSCLA2020 DAS warp")
        (directory/"download.json").write_text(json.dumps(dict(row, **record), indent=2)+"\n")
        return
    with ThreadPoolExecutor(a.jobs) as pool:
        list(pool.map(lambda row: fetch(row, a.out, a.dates, a.variance), rows))


if __name__ == "__main__":
    main()
