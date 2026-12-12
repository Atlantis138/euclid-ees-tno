"""Select WCS-backed DECam CCDs and download only their relevant pixels."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import io
import json
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS

import hashlib

HOST = "https://astroarchive.noirlab.edu"


def group_products(rows):
    groups = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r["exposure"] < 25 or r["ifilter"].split()[0] not in {"g", "r", "i", "z"}:
            continue
        key = Path(r["archive_filename"]).name.split("_oo")[0]
        groups[key][r["prod_type"]].append(r)
    for key, v in sorted(groups.items()):
        if not v["image"]:
            continue

        # Use a matching image and mask from a single processing version.
        def version(r):
            return Path(r["archive_filename"]).stem.split("_")[-1].split(".")[0]

        versions = {version(r) for r in v["dqmask"]}
        im = sorted(
            v["image"], key=lambda r: (version(r) not in versions, version(r) != "v1")
        )[0]
        dq = next((r for r in v["dqmask"] if version(r) == version(im)), None)
        yield key, im, dq


def header(n, work):
    path = work / "headers" / f"{n}.json"
    if not path.exists():
        r = requests.get(
            f"{HOST}/api/header/{n}/", params={"format": "json"}, timeout=(10, 55)
        )
        r.raise_for_status()
        d = r.json()
        path.write_text(json.dumps(d) + "\n")
    return json.loads(path.read_text())


def find_ccd(headers, row, pad_arcsec=20):
    radius = (
        max(
            row["operational_major_arcsec"],
            max(
                [
                    np.hypot(
                        (a - row["ra_deg"]) * 3600 * np.cos(np.deg2rad(row["dec_deg"])),
                        (b - row["dec_deg"]) * 3600,
                    )
                    for a, b in row["alternate_radec_deg"].values()
                ]
            ),
        )
        + pad_arcsec
    )
    chips = []
    for i, h in enumerate(headers[1:], 1):
        if not all(k in h for k in ("CTYPE1", "NAXIS1", "NAXIS2")):
            continue
        w = WCS(h).celestial
        x, y = (
            float(z) for z in w.world_to_pixel_values(row["ra_deg"], row["dec_deg"])
        )
        if not np.isfinite(x + y):
            continue
        xf = np.clip(x, 0, h["NAXIS1"] - 1)
        yf = np.clip(y, 0, h["NAXIS2"] - 1)
        d = 0.263 * np.hypot(x - xf, y - yf)
        if d <= radius:
            chips.append(
                dict(hdu=i, ccd=h["EXTNAME"], x=x, y=y, edge_distance_arcsec=float(d))
            )
    return chips


def plan(groups, work, threads):
    (work / "headers").mkdir(parents=True, exist_ok=True)

    def one(task):
        key, im, mask = task
        row = dict(key=key, image=im, mask=mask)
        try:
            h = header(im["md5sum"], work)
            chips = find_ccd(h, im)
            row.update(
                chips=chips,
                header_status="ok",
                date_obs=h[0].get("DATE-OBS"),
                filter=h[0].get("FILTER"),
                exposure=h[0].get("EXPTIME"),
            )
        except (requests.RequestException, ValueError, KeyError, IndexError) as e:
            row.update(chips=[], header_status=type(e).__name__)
        return row

    with ThreadPoolExecutor(threads) as pool:
        return list(pool.map(one, groups))


def fits_part(md5, hdu):
    r = requests.get(
        f"{HOST}/api/retrieve/{md5}/", params={"hdus": f"0,{hdu}"}, timeout=(15, 100)
    )
    r.raise_for_status()
    return fits.open(io.BytesIO(r.content), memmap=False)
