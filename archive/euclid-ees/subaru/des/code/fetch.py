"""Fetch CCD science and masks for the frozen DES exposure plan."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta
import json
from pathlib import Path
import sys

import requests

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT.parent/"validation/code"))
from decam import HOST, crop, find_ccd, header
from frozen import digest

FIELDS=["archive_filename","md5sum","dateobs_center","caldat","ra_center","dec_center",
        "proposal","exposure","ifilter","prod_type","proc_type","release_date"]


def chunk(utc):
    day=date.fromisoformat(utc)
    prev=(day-timedelta(days=1)).isoformat()
    q=dict(outfields=FIELDS,search=[["caldat",prev,utc],["instrument","decam"],
           ["proc_type","instcal"],["proposal","2012B-0001"],["ra_center",0,10],
           ["dec_center",-.8,5.5],["exposure",85,95]])
    r=requests.post(f"{HOST}/api/adv_search/find/",params={"limit":0},json=q,timeout=(12,65))
    r.raise_for_status()
    return dict(utc_day=utc,http=r.status_code,query=q,rows=r.json()[1:])


def version(row):
    return Path(row["archive_filename"]).name.rsplit("_",1)[-1].split(".")[0]


def make_jobs(work, threads):
    work.mkdir(parents=True,exist_ok=True)
    (work/"headers").mkdir(exist_ok=True)
    committed=json.loads((ROOT/"results/preimage_ccd_plan.json").read_text())
    committed=[r for r in committed if r["chips"]]
    nights=sorted({r["image"]["utc"][:10] for r in committed})
    bystamp=defaultdict(list)
    with ThreadPoolExecutor(threads) as pool:
        catalog=list(pool.map(chunk,nights))
    for block in catalog:
        for r in block["rows"]:
            bystamp[r["dateobs_center"]].append(r)
    jobs=[]
    for prior in committed:
        a=prior["image"]
        ms=bystamp[a["dateobs_center"]]
        versions=[m for m in ms if m["prod_type"]=="dqmask"]
        images=[m for m in ms if m["prod_type"]=="image"] or [a]
        m=next((v for v in versions if version(v)==version(a)),None)
        im=a
        if m is None and versions:
            common={version(v) for v in versions}
            solutions=[i for i in images if version(i) in common]
            if solutions:
                im=sorted(solutions,key=lambda z:version(z)!="v1")[0]
                m=next(v for v in versions if version(v)==version(im))
        row=dict(a,**{k:im[k] for k in ("md5sum","archive_filename")})
        if row["md5sum"]==a["md5sum"]:
            chips=prior["chips"]
        else:
            chips=find_ccd(header(row["md5sum"],work),row)
        key=Path(row["archive_filename"]).name.split("_oo")[0]
        jobs.append(dict(key=key,image=row,mask=m,chips=chips,selection_source=a["md5sum"]))
    unique={}
    for j in jobs:
        d=j["image"]["dateobs_center"],j["image"]["ifilter"]
        if d not in unique or (unique[d]["mask"] is None and j["mask"] is not None):
            unique[d]=j
    jobs=sorted(unique.values(),key=lambda r:r["image"]["utc"])
    (work/"jobs.json").write_text(json.dumps(jobs,indent=2)+"\n")
    (work/"metadata_queries.json").write_text(json.dumps(
        [dict({k:v for k,v in row.items() if k!="rows"},returned_products=len(row["rows"]))
         for row in catalog],indent=2)+"\n")
    return jobs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--year",required=True)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--prediction",type=Path,help="Prioritize the CCDs intersecting an independent refit's prediction")
    a=p.parse_args()
    cached=a.work/"jobs.json"
    jobs=json.loads(cached.read_text()) if cached.exists() else make_jobs(a.work,a.threads)
    (a.work/"frames").mkdir(exist_ok=True)
    todo=[(j,c) for j in jobs if j["image"]["utc"].startswith(a.year) for c in j["chips"]]
    if a.prediction:
        visits={r["exposure"]:r for r in json.loads(a.prediction.read_text())["visits"]}
        selected={}
        for j in jobs:
            if j["key"] not in visits:
                continue
            r=visits[j["key"]]
            ra,dec=r["trial_radec_deg"]
            im=dict(j["image"],ra_deg=ra,dec_deg=dec,alternate_radec_deg={"refit":[ra,dec]},
                    operational_major_arcsec=r["trial_3p44sigma_axes_arcsec"][0])
            selected[j["key"]]={c["ccd"] for c in find_ccd(header(im["md5sum"],a.work),im,pad_arcsec=12)}
        todo=[(j,c) for j,c in todo if c["ccd"] in selected.get(j["key"],set())]
    def one(pair):
        j,c=pair
        for attempt in range(2):
            try:
                row=crop(j,c,a.work)
                row["image_md5"]=j["image"]["md5sum"]
                row["mask_md5"]=j["mask"]["md5sum"] if j["mask"] else None
                return row
            except (requests.RequestException,ValueError,OSError,KeyError,IndexError) as e:
                error=dict(key=j["key"],ccd=c["ccd"],error=type(e).__name__,detail=str(e)[:230])
                if isinstance(e,requests.HTTPError):
                    error["http"]=e.response.status_code
        print(error,flush=True)
        return error
    with ThreadPoolExecutor(a.threads) as pool:
        rec=list(pool.map(one,todo))
    suffix="_predicted" if a.prediction else ""
    (a.work/f"downloads_{a.year}{suffix}.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(a.year,"science crops",sum("file" in r for r in rec),"of",len(todo),flush=True)


if __name__=="__main__":
    main()
