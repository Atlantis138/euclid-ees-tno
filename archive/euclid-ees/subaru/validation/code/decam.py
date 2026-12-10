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

from frozen import digest

HOST = "https://astroarchive.noirlab.edu"


def group_products(rows):
    groups=defaultdict(lambda:defaultdict(list))
    for r in rows:
        if r["exposure"]<25 or r["ifilter"].split()[0] not in {"g","r","i","z"}:
            continue
        key=Path(r["archive_filename"]).name.split("_oo")[0]
        groups[key][r["prod_type"]].append(r)
    for key,v in sorted(groups.items()):
        if not v["image"]:
            continue
        # Use a matching image and mask from a single processing version.
        def version(r):
            return Path(r["archive_filename"]).stem.split("_")[-1].split(".")[0]
        versions={version(r) for r in v["dqmask"]}
        im=sorted(v["image"],key=lambda r:(version(r) not in versions,version(r)!="v1"))[0]
        dq=next((r for r in v["dqmask"] if version(r)==version(im)),None)
        yield key,im,dq


def header(n, work):
    path=work/"headers"/f"{n}.json"
    if not path.exists():
        r=requests.get(f"{HOST}/api/header/{n}/",params={"format":"json"},timeout=(10,55))
        r.raise_for_status()
        d=r.json()
        path.write_text(json.dumps(d)+"\n")
    return json.loads(path.read_text())


def find_ccd(headers, row, pad_arcsec=20):
    radius=max(row["operational_major_arcsec"], max([
        np.hypot((a-row["ra_deg"])*3600*np.cos(np.deg2rad(row["dec_deg"])),(b-row["dec_deg"])*3600)
        for a,b in row["alternate_radec_deg"].values()])) + pad_arcsec
    chips=[]
    for i,h in enumerate(headers[1:],1):
        if not all(k in h for k in ("CTYPE1","NAXIS1","NAXIS2")):
            continue
        w=WCS(h).celestial
        x,y=(float(z) for z in w.world_to_pixel_values(row["ra_deg"],row["dec_deg"]))
        if not np.isfinite(x+y):
            continue
        xf=np.clip(x,0,h["NAXIS1"]-1)
        yf=np.clip(y,0,h["NAXIS2"]-1)
        d=.263*np.hypot(x-xf,y-yf)
        if d <= radius:
            chips.append(dict(hdu=i,ccd=h["EXTNAME"],x=x,y=y,edge_distance_arcsec=float(d)))
    return chips


def plan(groups,work,threads):
    (work/"headers").mkdir(parents=True,exist_ok=True)
    def one(task):
        key,im,mask=task
        row=dict(key=key, image=im, mask=mask)
        try:
            h=header(im["md5sum"],work)
            chips=find_ccd(h,im)
            row.update(chips=chips,header_status="ok",
                       date_obs=h[0].get("DATE-OBS"),filter=h[0].get("FILTER"),
                       exposure=h[0].get("EXPTIME"))
        except (requests.RequestException,ValueError,KeyError,IndexError) as e:
            row.update(chips=[],header_status=type(e).__name__)
        return row
    with ThreadPoolExecutor(threads) as pool:
        return list(pool.map(one,groups))


def fits_part(md5,hdu):
    r=requests.get(f"{HOST}/api/retrieve/{md5}/",params={"hdus":f"0,{hdu}"},timeout=(15,100))
    r.raise_for_status()
    return fits.open(io.BytesIO(r.content),memmap=False)


def crop(job, chip, work):
    im=job["image"]
    hdu=chip["hdu"]
    target=work/"frames"/f'{job["key"]}-{chip["ccd"]}.fits'
    if target.exists():
        return dict(key=job["key"],ccd=chip["ccd"],file=target.name,sha256=digest(target))
    pos=(im["ra_deg"],im["dec_deg"])
    radius=int(np.ceil((im["operational_major_arcsec"]+145)/.263))
    with fits_part(im["md5sum"],hdu) as h:
        img=h[1]
        ph=h[0].header.copy()
        w=WCS(img.header).celestial
        x,y=w.world_to_pixel_values(*pos)
        cut=Cutout2D(img.data,(float(x),float(y)),2*radius+1,wcs=w,mode="trim",copy=True)
        head=img.header.copy()
        for k in tuple(head):
            if k.startswith("PV") and k not in cut.wcs.to_header(relax=True):
                del head[k]
        head.update(cut.wcs.to_header(relax=True))
    mask=np.zeros_like(cut.data,dtype=np.int16)
    has_mask=job["mask"] is not None
    if has_mask:
        with fits_part(job["mask"]["md5sum"],hdu) as h:
            if h[1].header.get("EXTNAME")!=chip["ccd"]:
                raise ValueError("Image/mask CCD mismatch")
            mask=h[1].data[cut.slices_original].copy()
    ph["HASMASK"]=has_mask
    ph["ARCHMD5"]=im["md5sum"]
    tmp=target.with_suffix(".part")
    fits.HDUList([fits.PrimaryHDU(header=ph),fits.ImageHDU(cut.data,head,name="SCI"),
        fits.ImageHDU(mask,name="MASK")]).writeto(tmp,overwrite=True)
    tmp.replace(target)
    return dict(key=job["key"],ccd=chip["ccd"],file=target.name,sha256=digest(target),
                shape=list(cut.data.shape),has_mask=has_mask)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--predictions",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--threads",type=int,default=5)
    p.add_argument("--plan-only",action="store_true")
    p.add_argument("--band",default="")
    p.add_argument("--year",default="")
    a=p.parse_args()
    a.work.mkdir(parents=True,exist_ok=True)
    jobs_path=a.work/"jobs.json"
    if not jobs_path.exists() or a.plan_only:
        jobs=plan(group_products(json.loads(a.predictions.read_text())),a.work,a.threads)
        jobs_path.write_text(json.dumps(jobs,indent=2)+"\n")
    else:
        jobs=json.loads(jobs_path.read_text())
    print("DECam unique exposures",len(jobs),"intersecting",sum(bool(x["chips"]) for x in jobs),flush=True)
    if a.plan_only:
        return
    (a.work/"frames").mkdir(exist_ok=True)
    tasks=[(j,c) for j in jobs if (not a.band or j["image"]["ifilter"].split()[0] in a.band)
           and j["image"]["utc"].startswith(a.year) for c in j["chips"]]
    def one(pair):
        j,c=pair
        try:
            return crop(j,c,a.work)
        except (requests.RequestException,ValueError,IndexError,OSError) as e:
            row=dict(key=j["key"],ccd=c["ccd"],error=type(e).__name__)
            if isinstance(e,requests.HTTPError):
                row["http"]=e.response.status_code
            print(row,flush=True)
            return row
    with ThreadPoolExecutor(a.threads) as pool:
        rows=list(pool.map(one,tasks))
    (a.work/f'pixels-{a.year or "all"}-{a.band or "all"}.json').write_text(json.dumps(rows,indent=2)+"\n")
    print("DECam CCD crops",sum("file" in r for r in rows),"of",len(rows),flush=True)


if __name__=="__main__":
    main()
