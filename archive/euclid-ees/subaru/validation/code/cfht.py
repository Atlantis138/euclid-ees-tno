"""Fetch CADC SODA science-image cuts around the frozen CFHT ephemeris."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import io
import json
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

from frozen import digest

URL="https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync"


def download(row, work, max_radius):
    band=row["energy_bandpassName"].split(".")[0]
    radius=min(max_radius, row["operational_major_arcsec"]+65)
    label=row["productID"]
    out=dict(product=label,band=band,radius_arcsec=radius,utc=row["utc"],files=[])
    q=dict(ID=f"cadc:CFHT/{label}.fits.fz",CIRCLE=f'{row["ra_deg"]} {row["dec_deg"]} {radius/3600}')
    side=work/f"{label}.json"
    if side.exists():
        d=json.loads(side.read_text())
        if d.get("files") and all((work/f["file"]).exists() for f in d["files"]):
            return d
    try:
        r=requests.get(URL,params=q,timeout=(15,115))
        out["http"]=r.status_code
        if not r.ok:
            out["error"]=r.text[:300]
            return out
        with fits.open(io.BytesIO(r.content),memmap=False) as hdus:
            for i,h in enumerate(hdus):
                if h.data is None or h.data.ndim!=2:
                    continue
                w=WCS(h.header).celestial
                if not w.has_celestial or min(h.data.shape)<12:
                    continue
                x,y=(float(a) for a in w.world_to_pixel_values(row["ra_deg"],row["dec_deg"]))
                path=work/f"{label}-{i}.fits"
                ph=hdus[0].header.copy() if i else fits.Header()
                h1=fits.ImageHDU(h.data.astype(np.float32),h.header.copy(),name="SCI")
                mask=~np.isfinite(h1.data)
                hd=fits.HDUList([fits.PrimaryHDU(header=ph),h1,fits.ImageHDU(mask.astype("i2"),name="MASK")])
                temp=path.with_suffix(".part")
                hd.writeto(temp,overwrite=True)
                temp.replace(path)
                out["files"].append(dict(file=path.name,hdu=i,sha256=digest(path),shape=list(h.data.shape),
                                         x=x,y=y))
    except (requests.RequestException,ValueError,OSError,IndexError) as e:
        out["error"]=type(e).__name__
    finally:
        side.write_text(json.dumps(out,indent=2)+"\n")
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--predictions",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--oldest",default="2015")
    p.add_argument("--newest",default="2017")
    p.add_argument("--threads",type=int,default=3)
    p.add_argument("--max-radius",type=float,default=420)
    p.add_argument("--near-center",action="store_true",help="Skip footprints outside the capped cutout")
    a=p.parse_args()
    a.work.mkdir(parents=True,exist_ok=True)
    rows=json.loads(a.predictions.read_text())
    targets=[r for r in rows if a.oldest<=r["utc"][:4]<=a.newest and
             r["energy_bandpassName"].split(".")[0] in ("r","gri","i")
             and float(r["time_exposure"])>=80 and (not a.near_center or
             r.get("nominal_footprint_distance_arcsec",0) < a.max_radius)]
    with ThreadPoolExecutor(a.threads) as pool:
        out=list(pool.map(lambda r:download(r,a.work,a.max_radius),targets))
    (a.work/f"download-{a.oldest}-{a.newest}.json").write_text(json.dumps(out,indent=2)+"\n")
    print("CFHT exposures",len(targets),"with pixels",sum(bool(r["files"]) for r in out),flush=True)


if __name__=="__main__":
    main()
