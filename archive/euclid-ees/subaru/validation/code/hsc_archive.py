"""Probe older HSCLA footprints and read delivered single-visit headers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
import os
from pathlib import Path
import re
import tarfile

import requests
from astropy.io import fits
from astropy.time import Time

from frozen import HERE, project

URL="https://hscla.mtk.nao.ac.jp/das_cutout/la2020/cgi-bin/cutout"


def one(row,auth):
    q=dict(ra=f'{row["ra_deg"]}deg',dec=f'{row["dec_deg"]}deg',sw="8arcsec",sh="8arcsec",
           filter="HSC-R",image="true",mask="true",variance="false")
    result=dict(row)
    try:
        resp=requests.get(URL,params=dict(q,type="info"),auth=auth,allow_redirects=False,timeout=(10,30))
        result["info_http"]=resp.status_code
        if not resp.ok:
            return result
        result["tracts"]=[{k:r[k] for k in ("tract","rerun","filter","fullness")}
                          for r in resp.json() if r["rerun"]=="la2020"]
        if not result["tracts"]:
            return result
        visits={}
        with requests.get(URL,params=dict(q,type="warp",rerun="la2020",nodata="true"),
                          auth=auth,allow_redirects=False,timeout=(12,50),stream=True) as r:
            result["warp_http"]=r.status_code
            if not r.ok or "tar" not in r.headers.get("Content-Type",""):
                return result
            r.raw.decode_content=True
            with tarfile.open(fileobj=r.raw,mode="r|*") as archive:
                for member in archive:
                    m=re.fullmatch(r"warp-(\d+)\.fits",Path(member.name).name)
                    if not member.isfile() or not m:
                        continue
                    data=archive.extractfile(member).read()
                    h=fits.getheader(io.BytesIO(data))
                    times=Time(h["DATE-AVG"],scale=h["TIMESYS"].strip().lower())
                    utc=times.utc.isot
                    visits[m[1]]=dict(visit=int(m[1]),utc=utc,filter=h["FILTER"].strip(),
                                     exposure_s=float(h["EXPTIME"]))
        result["warp_visits"]=list(visits.values())
    except (requests.RequestException,ValueError,OSError,tarfile.TarError) as e:
        result["error"]=type(e).__name__
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--visit-dates",nargs="+",help="Probe exact dates seen in a first archive pass")
    p.add_argument("--kernel",type=Path)
    a=p.parse_args()
    ep=list(csv.DictReader((HERE/"results/frozen_ephemerides.csv").open()))
    targets=[f"{y}-{m}-16" for y in (2017,2018,2019,2021) for m in ("09","10","11")]
    hyd=[min((r for r in ep if r["site"]=="subaru" and r["utc"][:4]==t[:4]),
               key=lambda r:abs(float(Time(r["utc"]).mjd-Time(t).mjd))) for t in targets]
    if a.visit_dates:
        if not a.kernel:
            p.error("--visit-dates requires --kernel")
        dates=Time([d+"T11:00:00" for d in a.visit_dates],scale="utc")
        nominal,_,_=project(json.loads((HERE/"results/frozen_orbit.json").read_text()),
                            a.kernel,dates,"subaru",alternatives=False)
        hyd=[dict(utc=t.isot,ra_deg=float(q[0]),dec_deg=float(q[1])) for t,q in zip(dates,nominal)]
    auth=tuple(os.environ[k] for k in ("HSCLA_USERNAME","HSCLA_PASSWORD"))
    with ThreadPoolExecutor(3) as pool:
        out=list(pool.map(lambda r:one(r,auth),hyd))
    a.out.write_text(json.dumps(out,indent=2)+"\n")
    for r in out:
        print(r["utc"],r.get("info_http"),len(r.get("tracts",[])),r.get("warp_http"),len(r.get("warp_visits",[])))


if __name__=="__main__":
    main()
