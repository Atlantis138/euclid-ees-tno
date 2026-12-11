"""Build a DRAFT ADES (PSV) file of P1-574 astrometry for exchange.

Input: brief/supplement/astrometry.csv (positions already in the repository; nothing is re-measured).
Only the positions used in the adopted 2016-2023 orbit are written: Euclid 2023 (11), DECam 2023 (1),
Subaru 2020 (4), DES 2016/2018 (4). Euclid is space-based (MPC code 273): its geocentric ICRF position
in km at each obsTime is taken from JPL Horizons (spacecraft -680).

The file is NOT ready for submission. See brief/supplement_addendum/README.md for what must be settled first.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import requests
from astropy.time import Time

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / "brief/supplement/astrometry.csv"
OUT = REPO / "brief/supplement_addendum"
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"

BLOCKS = {
    "273": dict(name="Euclid", telescope=dict(name="Euclid", aperture="1.2", design="Reflector", detector="CCD"),
                observers=["Euclid Collaboration"]),
    "W84": dict(name="Cerro Tololo-DECam", telescope=dict(name="Blanco", aperture="4.0", design="Reflector", detector="CCD"),
                observers=["DES Collaboration"]),
    "T09": dict(name="Subaru Telescope, Maunakea",
                telescope=dict(name="Subaru", aperture="8.2", design="Reflector", detector="CCD"),
                observers=["Yoshida", "Chang", "Ito"]),  # surnames as in the FITS OBSERVER keyword
}
COLS = ["trkSub", "mode", "stn", "sys", "ctr", "pos1", "pos2", "pos3", "obsTime", "ra", "dec", "rmsRA", "rmsDec",
        "astCat", "mag", "band", "photCat", "notes", "remarks"]


def euclid_position(utc):
    import time
    jd = Time(utc, scale="utc").jd
    for attempt in range(5):
        try:
            return _euclid_position(jd)
        except (requests.RequestException, KeyError, IndexError):
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"Horizons failed for {utc}")


def _euclid_position(jd):
    r = requests.get(HORIZONS, timeout=60, params=dict(
        format="json", COMMAND="'-680'", CENTER="'500@399'", EPHEM_TYPE="'VECTORS'", REF_PLANE="'FRAME'",
        REF_SYSTEM="'ICRF'", OUT_UNITS="'KM-S'", VEC_TABLE="'2'", CSV_FORMAT="'YES'", TIME_TYPE="'UT'",
        TLIST=f"'{jd:.9f}'"))
    res = r.json()["result"]
    line = res.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()[0]
    f = [x.strip() for x in line.split(",")]
    return [float(f[2]), float(f[3]), float(f[4])]


def classify(row):
    obs, inst, status = row["observatory"], row["instrument"], row["status"]
    if "2004-2023 alternative fit only" in status or "not used in any fit" in status:
        return None
    if obs.startswith("Euclid"):
        return dict(stn="273", astCat="Gaia3", band="", notes="",
                    remarks="Euclid DR1 VIS single exposure; Gaia DR3 correction; " + row["exposure_id"].split(";")[0])
    if obs.startswith("Subaru"):
        return dict(stn="T09", astCat="UNK", band="Sr", notes="K",
                    remarks="HSCLA2020 r2 difference stack; warp WCS, Gaia DR3 check offsets <=0.043 arcsec")
    if inst.startswith("DECam r+i"):
        return dict(stn="W84", astCat="Gaia3", band="Sr", notes="K",
                    remarks="DECam r+i stack 2023-12-31 (exploratory measurement)")
    if inst.startswith("DECam (DES)"):
        return dict(stn="W84", astCat="UNK", band="Sr", notes="",
                    remarks="DES exposure " + row["exposure_id"] + "; archive image WCS")
    raise ValueError(row)


def fmt_time(utc):
    t = Time(utc, scale="utc")
    return t.strftime("%Y-%m-%dT%H:%M:%S") + f".{int(round((t.datetime.microsecond) / 1000)) % 1000:03d}Z"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trksub", default="P1574")
    a = p.parse_args()
    rows = list(csv.DictReader(SRC.open()))
    out = {k: [] for k in BLOCKS}
    for r in rows:
        c = classify(r)
        if c is None:
            continue
        rec = dict(trkSub=a.trksub, mode="CCD", stn=c["stn"], sys="", ctr="", pos1="", pos2="", pos3="",
                   obsTime=fmt_time(r["utc"]), ra=f"{float(r['ra_deg']):.7f}", dec=f"{float(r['dec_deg']):+.7f}",
                   rmsRA=f"{float(r['sigma_arcsec']):.3f}", rmsDec=f"{float(r['sigma_arcsec']):.3f}",
                   astCat=c["astCat"], mag=f"{float(r['mag']):.2f}" if r["mag"] else "",
                   band=c["band"] if r["mag"] else "", photCat="", notes=c["notes"], remarks=c["remarks"])
        if c["stn"] == "273":
            x, y, z = euclid_position(r["utc"])
            rec.update(sys="ICRF_KM", ctr="399", pos1=f"{x:.3f}", pos2=f"{y:.3f}", pos3=f"{z:.3f}")
        out[c["stn"]].append(rec)
    lines = []
    for stn, recs in out.items():
        if not recs:
            continue
        b = BLOCKS[stn]
        space = stn == "273"
        cols = [c for c in COLS if space or c not in ("sys", "ctr", "pos1", "pos2", "pos3")]
        if not any(r["mag"] for r in recs):
            cols = [c for c in cols if c not in ("mag", "band", "photCat")]
        else:
            cols = [c for c in cols if c != "photCat"]
        if not any(r["notes"] for r in recs):
            cols = [c for c in cols if c != "notes"]
        lines += ["# version=2017", "# observatory", f"! mpcCode {stn}", f"! name {b['name']}",
                  "# submitter", "! name W. Peng",
                  "# observers"] + [f"! name {n}" for n in b["observers"]] + [
                  "# measurers", "! name W. Peng",
                  "# telescope"] + [f"! {k} {v}" for k, v in b["telescope"].items()] + [
                  "# comment", "! line DRAFT for exchange, not a submission. Archival measurements of P1-574.",
                  "|".join(cols)]
        for r in recs:
            lines.append("|".join(r[c] for c in cols))
        lines.append("")
    OUT.mkdir(exist_ok=True)
    f = OUT / "P1-574_astrometry_ADES_draft.psv"
    f.write_text("\n".join(lines))
    man = dict(source=str(SRC.relative_to(REPO)), source_sha256=hashlib.sha256(SRC.read_bytes()).hexdigest(),
               output=f.name, output_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
               n_rows={k: len(v) for k, v in out.items()}, euclid_positions="JPL Horizons -680, CENTER 500@399, ICRF, km",
               built_utc=Time.now().isot[:19])
    (OUT / "MANIFEST.json").write_text(json.dumps(man, indent=1) + "\n")
    print(json.dumps(man, indent=1))


if __name__ == "__main__":
    main()
