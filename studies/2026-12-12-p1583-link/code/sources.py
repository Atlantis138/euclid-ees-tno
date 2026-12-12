"""Acquire bulk inputs absent from git. Use the frozen manifest to check versions."""

import json, hashlib, requests
from pathlib import Path

urls = {
    "itf.gz": "https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz",
    "Distant.txt": "https://www.minorplanetcenter.net/iau/MPCORB/Distant.txt",
    "de440s.bsp": "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp",
}
for db in ["dp2_visits.db", "prelsst_20260619_visits.db"]:
    urls[db] = "https://s3df.slac.stanford.edu/data/rubin/sim-data/prelsst/" + db
manifest = json.load(open("results/MANIFEST.json"))["bytes_sha256"]
for key, url in urls.items():
    f = Path("/tmp") / key
    if not f.exists():
        with requests.get(url, stream=True, timeout=160) as r:
            r.raise_for_status()
            with f.open("wb") as fp:
                for block in r.iter_content(1024 * 1024):
                    fp.write(block)
    with f.open("rb") as fp:
        if hashlib.file_digest(fp, "sha256").hexdigest() != manifest[key][1]:
            print(key, "version changed")
f = Path("/tmp/gaia.csv")
if not f.exists():
    q = "SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',12.817,5.741,0.05))"
    r = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
        timeout=60,
    )
    r.raise_for_status()
    f.write_bytes(r.content)
