"""Shared helpers for the Euclid Ecliptic Survey (EES) phase-0 pipeline.

Everything that talks to the network goes through here, so each step script
only needs a single `python3 euclid-ees/pipeline/NN_*.py` invocation.
"""
import csv
import io
import json
import os
import time
import urllib.error
import urllib.parse
import http.client
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, "work")          # large files; symlink to scratch, gitignored
DATA = os.path.join(os.path.dirname(HERE), "data")   # small results, committed
os.makedirs(WORK, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

ESA_TAP = "https://eas.esac.esa.int/tap-server/tap/sync"
S3 = "https://nasa-irsa-euclid-dr1.s3.amazonaws.com"
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
SKYBOT = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
EUCLID = "500@-680"          # Horizons observer code: Euclid spacecraft

# EES window (from the phase-0 probe): 2023-12-23 .. 2023-12-31, RA 6-14, Dec 2-6.5
MJD0, MJD1 = 60301.0, 60310.0
BOX = dict(ra0=6.0, ra1=14.0, dec0=2.0, dec1=6.5)


def get(url, data=None, timeout=300, retries=4, headers=None):
    """GET (or POST if data is a dict) with retries and backoff; returns bytes."""
    body = urllib.parse.urlencode(data).encode() if isinstance(data, dict) else data
    last = None
    for k in range(retries + 1):
        try:
            req = urllib.request.Request(url, data=body, headers=headers or {})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError, http.client.HTTPException) as e:
            last = e
            if isinstance(e, urllib.error.HTTPError) and e.code in (400, 403, 404, 416):
                raise
            time.sleep(min(60, 4 * 2 ** k))
    raise RuntimeError(f"failed after {retries + 1} tries: {url}: {last}")


def tap(query, url=ESA_TAP):
    """Run a synchronous ADQL query; return a list of dicts (strings)."""
    raw = get(url, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)).decode()
    if raw.lstrip().startswith("<"):
        raise RuntimeError("TAP error:\n" + raw[:2000])
    return list(csv.DictReader(io.StringIO(raw)))


def s3_list(prefix):
    """List (key, size) under an S3 prefix of the DR1 bucket (anonymous)."""
    out, token = [], None
    while True:
        q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
        if token:
            q["continuation-token"] = token
        x = get(S3 + "/?" + urllib.parse.urlencode(q)).decode()
        import re
        for k, s in re.findall(r"<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>", x):
            out.append((k, int(s)))
        m = re.search(r"<NextContinuationToken>([^<]*)</NextContinuationToken>", x)
        if not m:
            return out
        token = m.group(1)


def load(name):
    p = name if os.path.isabs(name) else os.path.join(DATA, name)
    with open(p) as f:
        return json.load(f)


def save(name, obj):
    p = name if os.path.isabs(name) else os.path.join(DATA, name)
    tmp = p + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, ensure_ascii=False)
    os.replace(tmp, p)
    return p


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def s3_url(obs, name, prefix="VIS"):
    return f"{S3}/dr1/{prefix}/{obs}/{name}"


def fits_index(url, max_hdu=2000):
    """Walk a remote FITS file's headers with HTTP range requests.
    Returns a list of dicts: hdu, header (astropy Header), hdr_start, data_start, data_bytes."""
    from astropy.io import fits
    out, off = [], 0
    for h in range(max_hdu):
        buf = b""
        while True:
            try:
                chunk = get(url, headers={"Range": f"bytes={off + len(buf)}-{off + len(buf) + 28799}"})
            except urllib.error.HTTPError as e:
                if e.code == 416:      # past end of file
                    return out
                raise
            if not chunk:
                return out
            buf += chunk
            # find END card on an 80-char boundary
            end = None
            for i in range(0, len(buf) - 79, 80):
                if buf[i:i + 8] == b"END     ":
                    end = i
                    break
            if end is not None:
                break
            if len(chunk) < 28800:
                return out
        hlen = ((end + 80 + 2879) // 2880) * 2880
        hdr = fits.Header.fromstring(buf[:end + 80].decode("ascii", "replace"))
        nax = hdr.get("NAXIS", 0)
        n = abs(hdr.get("BITPIX", 8)) // 8 if nax else 0
        for k in range(1, nax + 1):
            n *= hdr.get(f"NAXIS{k}", 0)
        n = (n + hdr.get("PCOUNT", 0)) * hdr.get("GCOUNT", 1) if nax else 0
        dlen = ((n + 2879) // 2880) * 2880
        out.append(dict(hdu=h, header=hdr, hdr_start=off, data_start=off + hlen, data_bytes=n))
        off += hlen + dlen
    return out


T_OFFSET_S = 9.3      # DECISIONS.md D3: true exposure midpoint = start + EXPTIME/2 + 9.3 s


def frame_mid_jd(f):
    return f["mjd"] + 2400000.5 + (f["exp"] / 2 + T_OFFSET_S) / 86400


def stack_epoch_jd(o):
    """Exposure-weighted mean of the VIS frame midpoints of an observation (UTC JD)."""
    import numpy as np
    t = [frame_mid_jd(f) for f in o["vis"]]
    return float(np.average(t, weights=[f["exp"] for f in o["vis"]]))


def stack_cutout(obs, ra, dec, half=60, kind="stk"):
    """Cut a (2*half+1)^2 stamp from a remote VIS stack (STK or WGT) with one HTTP range request.
    Returns (img, x0, y0, wcs_header_string). Header indexes are cached in work/hdr_<obs>_<kind>.txt."""
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    name = inv[obs][kind][0][0]
    url = s3_url(obs, name)
    hp = os.path.join(WORK, f"hdr_{obs}_{kind}.txt")
    if not os.path.exists(hp):
        e = fits_index(url, max_hdu=1)[0]
        with open(hp, "w") as f:
            f.write(json.dumps(dict(hdr=e["header"].tostring(), data_start=e["data_start"])))
    meta = json.load(open(hp))
    h = fits.Header.fromstring(meta["hdr"])
    w = WCS(h)
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    x, y = w.all_world2pix(ra, dec, 0)
    xi, yi = int(round(float(x))), int(round(float(y)))
    y0, y1 = max(0, yi - half), min(ny, yi + half + 1)
    x0, x1 = max(0, xi - half), min(nx, xi + half + 1)
    if y1 <= y0 or x1 <= x0:
        return None
    a = meta["data_start"] + (y0 * nx) * 4
    b = meta["data_start"] + ((y1 - 1) * nx + nx) * 4 - 1
    raw = get(url, headers={"Range": f"bytes={a}-{b}"})
    rows = np.frombuffer(raw, ">f4").reshape(y1 - y0, nx)
    return rows[:, x0:x1].astype("f4"), x0, y0, w.to_header(relax=True).tostring(), float(x), float(y)
