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
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
            last = e
            if isinstance(e, urllib.error.HTTPError) and e.code in (400, 403, 404):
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
