"""Query known-object services at the measured Subaru astrometry."""
import argparse
import csv
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.time import Time
import requests


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--astrometry",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    with a.astrometry.open() as f:
        rows=[r for r in csv.DictReader(f) if r["peak"]=="1"]
    sky=[]
    for r in rows:
        q={"-ep":float(Time(r["utc"],scale="utc").jd),"-ra":float(r["ra_deg"]),
           "-dec":float(r["dec_deg"]),"-rd":.05,"-mime":"text","-output":"all","-loc":"568",
           "-filter":"0","-objFilter":"111","-from":"Euclid-EES-Subaru"}
        try:
            resp=requests.get("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php",
                              params=q,timeout=35)
            sky.append(dict(utc=r["utc"],params=q,http=resp.status_code,result=resp.text))
        except requests.RequestException as exc:
            sky.append(dict(utc=r["utc"],params=q,error=type(exc).__name__))
    r=rows[len(rows)//2]
    s=SkyCoord(float(r["ra_deg"]),float(r["dec_deg"]),unit="deg")
    q={"mpc-code":568,"obs-time":r["utc"].split(".")[0],
       "fov-ra-center":str(s.ra.to_string(unit="hourangle",sep="-",precision=2,pad=True)),
       "fov-dec-center":str(s.dec.to_string(unit="deg",sep="-",precision=1,pad=True)),
       "fov-ra-hwidth":.05,"fov-dec-hwidth":.05,"two-pass":"true","suppress-first-pass":"true",
       "mag-required":"false","req-elem":"false","vmag-lim":27,"sb-kind":"a"}
    try:
        resp=requests.get("https://ssd-api.jpl.nasa.gov/sb_ident.api",params=q,timeout=80)
        jpl=dict(params=q,http=resp.status_code,result=resp.json())
    except (requests.RequestException,ValueError) as exc:
        jpl=dict(params=q,error=type(exc).__name__)
    a.out.write_text(json.dumps(dict(skybot=sky,jpl=jpl),indent=2)+"\n")
    print("SkyBoT",[(r["utc"],r.get("http")) for r in sky],"JPL",jpl)


if __name__=="__main__":
    main()
