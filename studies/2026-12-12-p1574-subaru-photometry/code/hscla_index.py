"""Index HSCLA la2020 CORR frames of 2020-10-14..17 (HSC-R2): per visit, read headers by HTTP Range and find the CCD
whose WCS contains the predicted P1-574 position.

Authentication is injected by the environment's proxy (no credentials are read or stored here).

usage: python3 hscla_index.py --phot $WORK/phot --kernel de440s.bsp --work $WORK/hscla --out results/hscla_index.json
"""
import argparse, io, json, re, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

BASE = "https://hscla.mtk.nao.ac.jp/archive/files/la2020"
DIRS = ["03209", "03210", "03211", "03212"]
S = requests.Session()


def headers(url, nbytes=40 * 2880 * 4):
    for k in range(5):
        try:
            r = S.get(url, headers={"Range": f"bytes=0-{nbytes - 1}"}, timeout=60)
            r.raise_for_status()
            b = r.content
            out, pos = [], 0
            while pos < len(b) and len(out) < 2:
                end = b.find(b"END" + b" " * 77, pos)
                while end >= 0 and (end - pos) % 80:
                    end = b.find(b"END" + b" " * 77, end + 1)
                if end < 0:
                    break
                h = fits.Header.fromstring(b[pos:end + 80].decode("ascii", "replace"))
                out.append(h)
                hlen = ((end + 80 - pos + 2879) // 2880) * 2880
                nax = h.get("NAXIS", 0)
                size = 0
                if nax and not h.get("ZIMAGE"):
                    size = abs(h["BITPIX"]) // 8 * int(np.prod([h[f"NAXIS{i}"] for i in range(1, nax + 1)]))
                    size += h.get("PCOUNT", 0)
                elif h.get("ZIMAGE") or h.get("XTENSION") == "BINTABLE":
                    size = h["NAXIS1"] * h["NAXIS2"] + h.get("PCOUNT", 0)
                pos += hlen + ((size + 2879) // 2880) * 2880
            return out
        except requests.RequestException:
            time.sleep(2 + 3 * k)
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phot", type=Path, required=True, help="$WORK/phot (nodes_state.json and the copied subaru/validation code)")
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    sys.path.insert(0, str(a.phot / "subaru/validation/code"))
    import frozen  # archived projection code, run from the $WORK copy
    state = json.loads((a.phot / "nodes_state.json").read_text())
    a.work.mkdir(parents=True, exist_ok=True)
    rows = []
    for d in DIRS:
        html = S.get(f"{BASE}/{d}/HSC-R2/corr/", timeout=120).text
        names = sorted(set(re.findall(r"CORR-(\d{7})-(\d{3})\.fits", html)))
        visits = sorted(set(v for v, _ in names))
        ccds = {v: sorted(c for vv, c in names if vv == v) for v in visits}
        for v in visits:
            rows.append(dict(dir=d, visit=int(v), ccds=ccds[v]))
    # one header per visit (centre CCD 050 or first available) for time, exposure, boresight
    def vhead(r):
        c = "050" if "050" in r["ccds"] else r["ccds"][0]
        hs = headers(f"{BASE}/{r['dir']}/HSC-R2/corr/CORR-{r['visit']:07d}-{c}.fits")
        h = hs[0]
        return dict(r, date_obs=h.get("DATE-OBS"), ut=h.get("UT-STR") or h.get("UT"), mjd=h.get("MJD-STR") or h.get("MJD"),
                    exptime=float(h.get("EXPTIME", 0)), ra_bore=h.get("RA2000"), dec_bore=h.get("DEC2000"), filt=h.get("FILTER01"))
    with ThreadPoolExecutor(8) as ex:
        rows = list(ex.map(vhead, rows))
    rows = [r for r in rows if r["exptime"] >= 60]
    t = Time([r["mjd"] for r in rows], format="mjd", scale="utc")
    radec, cov, _ = frozen.project(state, a.kernel, t, "subaru", alternatives=False)
    for r, (ra, dec), cv in zip(rows, radec, cov):
        r["pred_radec"] = [float(ra), float(dec)]
        r["pred_cov_en_arcsec2"] = np.asarray(cv).tolist()
    # find the CCD: scan all CCDs of the first visit of each night, then check that CCD (+ neighbours) per visit
    def ccd_contains(r, c):
        hs = headers(f"{BASE}/{r['dir']}/HSC-R2/corr/CORR-{r['visit']:07d}-{c}.fits")
        if not hs or len(hs) < 2:
            return None
        w = WCS(hs[1])
        x, y = w.world_to_pixel_values(*r["pred_radec"])
        nx, ny = hs[1].get("ZNAXIS1", hs[1].get("NAXIS1")), hs[1].get("ZNAXIS2", hs[1].get("NAXIS2"))
        return dict(ccd=c, x=float(x), y=float(y), nx=nx, ny=ny, inside=bool(20 < x < nx - 20 and 20 < y < ny - 20))
    found = {}
    for d in DIRS:
        first = next((r for r in rows if r["dir"] == d), None)
        if first is None:
            continue
        with ThreadPoolExecutor(12) as ex:
            res = [x for x in ex.map(lambda c: ccd_contains(first, c), first["ccds"]) if x]
        found[d] = [x["ccd"] for x in res if x["inside"]]
        print(d, "candidate CCDs", found[d], flush=True)
    def per_visit(r):
        res = [ccd_contains(r, c) for c in found.get(r["dir"], []) if c in r["ccds"]]
        r["hits"] = [x for x in res if x and x["inside"]]
        return r
    with ThreadPoolExecutor(8) as ex:
        rows = list(ex.map(per_visit, rows))
    a.out.write_text(json.dumps(dict(base=BASE, note="exptime >= 60 s visits; hits = CCDs containing the predicted position (>20 px from edge)",
                                     visits=rows), indent=1) + "\n")
    for d in DIRS:
        rr = [r for r in rows if r["dir"] == d]
        print(d, len(rr), "visits >=60s;", sum(bool(r["hits"]) for r in rr), "with target on a CCD")


if __name__ == "__main__":
    main()
