"""Inspect actual archival and independent static-sky pixels around a trial peak."""
import argparse
import io
import json
from pathlib import Path
import sys

from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests
from scipy.ndimage import map_coordinates

from frozen import HERE
from imaging import exposures, process

sys.path.insert(0,str(HERE.parent/"code"))
from vet import assess, X, Y


def legacy(ra,dec,band="r",size=41):
    u="https://www.legacysurvey.org/viewer/fits-cutout"
    r=requests.get(u,params=dict(ra=ra,dec=dec,layer="ls-dr10",bands=band,
                                 pixscale=.2,size=size),timeout=(6,22))
    r.raise_for_status()
    with fits.open(io.BytesIO(r.content)) as h:
        data=np.squeeze(h[0].data)
        w=WCS(h[0].header).celestial
        x,y=w.world_to_pixel_values(ra+X/(3600*np.cos(np.deg2rad(dec))),dec+Y/3600)
        return map_coordinates(data,[y,x],order=1,mode="constant",cval=np.nan,prefilter=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--site",required=True)
    p.add_argument("--group",required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--search",type=Path,required=True)
    p.add_argument("--predictions",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    search=json.loads((a.search/"imaging.json").read_text())[a.group]
    catalog=np.load(a.search/"static_catalog.npy")
    best={v["source"]:v for v in search["peak_visits"] if v["snr"] is not None and v["snr"]>=3}
    found={}
    for path,row in exposures(a.site,a.predictions,a.work):
        if row["source"] not in best:
            continue
        v=best[row["source"]]
        item,detail=process(path,row,catalog)
        if item is None:
            continue
        r,w,_,_,zp,shift,_,seeing,_=item
        scale=np.array([3600*np.cos(np.deg2rad(row["dec_deg"])),3600])
        ra,dec=np.array(v["exposure_center_ra_dec"])+np.array(v["roundtrack_offset_arcsec"])/scale
        x,y=w.world_to_pixel_values(ra+X/scale[0],dec+Y/scale[1])
        with fits.open(path) as hd:
            d=np.asarray(hd["SCI"].data,dtype="f4")
            bad=(hd["MASK"].data!=0)|~np.isfinite(d)
            if a.site=="cfht":bad|=d<=1
            raw=map_coordinates(np.where(bad,np.nan,d),[y+shift[1],x+shift[0]],
                                order=1,cval=np.nan,prefilter=False)
        n=np.isfinite(raw).sum()
        if n<700 or (row["source"] in found and found[row["source"]][0]>=n):
            continue
        fit=assess(raw[None,:,:],np.array([row["mjd_utc"]]))
        if not fit:
            continue
        f,col=fit
        f["fit_radec_deg"]=(np.array([ra,dec])+np.array(f["offset_en_arcsec"])/scale).tolist()
        f["r_equiv_mag_aperture_approx"]=float(zp-2.5*np.log10(f["flux_ab27"]*(.168/detail["pixel_arcsec"])**2)) if (
           zp is not None and f["flux_ab27"]>0) else None
        f.update(source=row["source"],band=row["band"],utc=row["utc"],file=path.name,
                 source_flux_counts=float(f["flux_ab27"]*(.168/detail["pixel_arcsec"])**2),
                 measured_near_expected_radec_deg=[float(ra),float(dec)],
                 references_fwhm_arcsec=seeing)
        for unused in ("flux_ab27","mag_ab"):
            f.pop(unused)
        found[row["source"]]=(n,f,raw,ra,dec)
    if not found:
        raise ValueError("No science stamps had usable pixels")
    ordered=sorted(found.values(),key=lambda x:x[1]["utc"])
    fig,ax=plt.subplots(len(ordered),2,figsize=(7,3.2*len(ordered)),squeeze=False,layout="constrained")
    measurements=[]
    for i,(_,r,d,ra,dec) in enumerate(ordered):
        try:
            ls=legacy(ra,dec)
            r["legacy_image_available"]=True
        except (requests.RequestException,ValueError,OSError):
            ls=np.full_like(d,np.nan)
            r["legacy_image_available"]=False
        for j,im in enumerate([d,ls]):
            clean=im[np.isfinite(im)]
            if len(clean):
                ax[i,j].imshow(im,cmap="gray",origin="lower",extent=[-4.1,4.1,-4.1,4.1],
                               vmin=np.percentile(clean,25),vmax=np.percentile(clean,99))
            ax[i,j].axvline(0,color="#53caff",alpha=.45,lw=.6)
            ax[i,j].axhline(0,color="#53caff",alpha=.45,lw=.6)
            ax[i,j].set(xticks=[],yticks=[],title=(r["utc"] if j==0 else "Legacy Surveys DR10 r"))
        measurements.append(r)
    fig.savefig(a.out/f"{a.group}-stamps.png",dpi=150)
    (a.out/f"{a.group}-stamps.json").write_text(json.dumps(measurements,indent=2)+"\n")
    print(json.dumps(measurements,indent=2))


if __name__=="__main__":
    main()
