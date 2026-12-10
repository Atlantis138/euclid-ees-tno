"""Validate a faint multi-visit peak with aligned images and independent date groups."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from astropy.io import fits
from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter
import requests

from imaging import COLORS, exposures, process, sigma
from vet_image import legacy, X, Y, assess


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--search",type=Path,required=True)
    p.add_argument("--group",default="decam-2024-season")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--bands",default="griz")
    p.add_argument("--r-template",action="store_true",help="Use the common r-band reference diagnostic")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    d=json.loads((a.search/"imaging.json").read_text())[a.group]
    catalog=np.load(a.search/"static_catalog.npy")
    selected={r["source"]:r for r in d["peak_visits"] if r["snr"] is not None}
    rows={}
    for path,row in exposures("decam",None,a.work):
        key=row["source"]
        if key not in selected or row["band"] not in a.bands:
            continue
        checked,cal=process(path,row,catalog,halo=True)
        if not checked:
            continue
        _,w,_,noise,zp,shift,_,seeing,_=checked
        if zp is None or seeing>=1.75:
            continue
        info=selected[key]
        scale=np.array([3600*np.cos(np.deg2rad(row["dec_deg"])),3600])
        ra,dec=np.array(info["exposure_center_ra_dec"])+np.array(info["roundtrack_offset_arcsec"])/scale
        xx,yy=w.world_to_pixel_values(ra+X/scale[0],dec+Y/3600)
        with fits.open(path) as h:
            x=np.asarray(h["SCI"].data,dtype="f4")
            mask=(h["MASK"].data!=0)|~np.isfinite(x)
            cut=map_coordinates(np.where(mask,np.nan,x),[yy+shift[1],xx+shift[0]],order=1,
                                prefilter=False,cval=np.nan)
        if not np.isfinite(cut[17:24,17:24]).all() or (
            key in rows and np.sum(np.isfinite(cut))<=rows[key]["valid_count"]):
            continue
        pixel=cal["pixel_arcsec"]
        cut=(cut-np.nanmedian(cut))*10**((27-zp)/2.5)*(.2/pixel)**2
        fwhm=1.75
        blur=np.sqrt(fwhm**2-seeing**2)/2.355/.2
        blur_weight=gaussian_filter(np.isfinite(cut).astype(float),blur)
        image=gaussian_filter(np.nan_to_num(cut),blur)
        image[blur_weight<.98]=np.nan
        rows[key]=dict(exposure=key,utc=row["utc"],mjd=row["mjd_utc"],band=row["band"],
                       sky=[ra,dec],seeing=seeing,image=image,valid_count=int(np.isfinite(cut).sum()))
    ordered=sorted(rows.values(),key=lambda h:h["mjd"])
    def reference(row):
        try:
            back=legacy(*row["sky"],band="r" if a.r_template else row["band"],size=41 if a.r_template else 81)
        except (requests.RequestException,ValueError,OSError):
            return np.full_like(X,np.nan)
        back=gaussian_filter(back-np.nanmedian(back),np.sqrt(1.75**2-1.25**2)/2.355/.2)
        color=0. if a.r_template else COLORS[row["band"]]
        return back*10**((27-22.5+color)/2.5)
    with ThreadPoolExecutor(5) as pool:
        for r,im in zip(ordered,pool.map(reference,ordered)):
            r["static"]=im
            r["diff"]=r["image"]-im
    days=sorted(set(r["utc"][:10] for r in ordered))
    groups={
      "all":ordered,
      "epoch_A":[r for r in ordered if days.index(r["utc"][:10])%2==0],
      "epoch_B":[r for r in ordered if days.index(r["utc"][:10])%2==1],
      "early":[r for r in ordered if days.index(r["utc"][:10])<len(days)//2],
      "late":[r for r in ordered if days.index(r["utc"][:10])>=len(days)//2],
      "r_only":[r for r in ordered if r["band"]=="r"],
      "i_only":[r for r in ordered if r["band"]=="i"],
    }
    res={}
    fig,axs=plt.subplots(len(groups),3,figsize=(8.7,2.7*len(groups)),layout="constrained")
    for k,(name,g) in enumerate(groups.items()):
        if not g:
            continue
        ts=np.array([r["mjd"] for r in g])
        record=dict(exposures=[r["exposure"] for r in g],dates=sorted(set(r["utc"][:10] for r in g)))
        for j,col in enumerate(("image","static","diff")):
            cube=np.array([r[col] for r in g])
            summary=assess(cube,ts)
            if summary is None:
                stack=np.nanmedian(cube,axis=0)
            else:
                r,stack=summary
                # assess uses HSC's 0.168 arcsec pixel normalization. Images here
                # have been rescaled to the 0.2 arcsec grid pixel area.
                r["flux_ab27"]*=(.168/.2)**2
                r["mag_ab"]=float(27-2.5*np.log10(r["flux_ab27"])) if r["flux_ab27"]>0 else None
                r["utc"]=Time(r["effective_mjd_utc"],format="mjd",scale="utc").isot
                radius=np.hypot(X,Y)
                keep=np.isfinite(stack)&(radius<3.5)
                profile=np.exp(-.5*(radius/(1.75/2.355))**2)
                A=np.stack([profile[keep],np.ones(keep.sum())],axis=1)
                amp,base=np.linalg.lstsq(A,stack[keep],rcond=None)[0]
                flux=float(amp*2*np.pi*(1.75/2.355/.2)**2)
                r["forced_psf_flux_ab27"]=flux
                r["forced_psf_mag_ab"]=float(27-2.5*np.log10(flux)) if flux>0 else None
                record[col]=r
            good=stack[np.isfinite(stack)]
            if len(good):
                rms=sigma(good)
                axs[k,j].imshow(stack,origin="lower",cmap="gray",extent=[-4.1,4.1,-4.1,4.1],vmin=-2*rms,vmax=5*rms)
            axs[k,j].plot(0,0,"+",color="#54c4e7")
            axs[k,j].set(xticks=[],yticks=[],title=col if k==0 else None)
            if j==0:axs[k,j].set_ylabel(name)
        res[name]=record
    fig.savefig(a.out/"decam_peak_stacks.png",dpi=155)
    (a.out/"decam_peak_stacks.json").write_text(json.dumps(res,indent=2)+"\n")
    print(json.dumps(res,indent=2))


if __name__=="__main__":
    main()
