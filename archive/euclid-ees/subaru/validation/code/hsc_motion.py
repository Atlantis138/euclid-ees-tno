"""Measure the held-out HSC source's actual motion over the 14 October sequence."""
import argparse
import csv
from pathlib import Path
import json
import sys

from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.stats import theilslopes

from frozen import HERE, project

sys.path.insert(0,str(HERE.parent/"code"))
from search import read_images
from vet import assess, X, Y


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tile",type=Path,required=True)
    p.add_argument("--kernel",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    obs=[]
    for f in sorted(a.tile.glob("warp-*.json")):
        r=json.loads(f.read_text())
        if r["utc"].startswith("2020-10-14") and r["exposure_s"]==150:
            d,valid,w=read_images(f.with_suffix(".fits"))
            if valid.sum()>1000:
                obs.append((r,np.where(valid,d-np.median(d[valid]),np.nan),w))
    obj=json.loads((HERE/"results/frozen_orbit.json").read_text())
    times=Time([r["mjd_utc"] for r,_,_ in obs],format="mjd",scale="utc")
    pred,_,_=project(obj,a.kernel,times,"subaru",alternatives=False)
    rows=[]
    image=[]
    for j,((r,d,w),(ra,dec)) in enumerate(zip(obs,pred)):
        x,y=w.world_to_pixel_values(ra+X/(3600*np.cos(np.deg2rad(dec))),dec+Y/3600)
        science=map_coordinates(d,[y,x],order=1,cval=np.nan,prefilter=False)
        models=[]
        for k in np.flatnonzero(abs(times.mjd-times.mjd[j])*1440>=85):
            _,sky,ws=obs[k]
            xx,yy=ws.world_to_pixel_values(ra+X/(3600*np.cos(np.deg2rad(dec))),dec+Y/3600)
            models.append(map_coordinates(sky,[yy,xx],order=1,cval=np.nan,prefilter=False))
        if len(models)<4:
            continue
        template=np.nanmedian(models,axis=0)
        diff=science-template
        fitted=assess(diff[None],times.mjd[j:j+1])
        if fitted is None:
            continue
        f,_=fitted
        east,north=f["offset_en_arcsec"]
        if f["peak_snr_pixel"]<3 or max(abs(east),abs(north))>.8:
            continue
        image.append((j,science,template,diff))
        rows.append(dict(visit=r["visit"],utc=r["utc"],jd_utc=float(times.utc.jd[j]),
                         ra_deg=float(ra+east/(3600*np.cos(np.deg2rad(dec)))),
                         dec_deg=float(dec+north/3600),pred_ra_deg=float(ra),pred_dec_deg=float(dec),
                         oc_east_arcsec=east,oc_north_arcsec=north,
                         fitted_r2_mag=f["mag_ab"],fwhm_arcsec=f["fwhm_arcsec"],pixel_peak_snr=f["peak_snr_pixel"]))
    with (a.out/"hsc_per_visit_astrometry.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    t=(np.array([r["jd_utc"] for r in rows])-np.median(times.utc.jd))*24
    scale=np.array([3600*np.cos(np.deg2rad(pred[0,1])),3600])
    center=np.median(pred,axis=0)
    data=np.array([[r["ra_deg"],r["dec_deg"]] for r in rows])
    ep=np.array([[r["pred_ra_deg"],r["pred_dec_deg"]] for r in rows])
    observed=(data-center)*scale
    predicted=(ep-center)*scale
    velocities={}
    fig,axs=plt.subplots(2,1,figsize=(8.8,5.8),layout="constrained",sharex=False)
    for k,label in enumerate(("East","North")):
        x=theilslopes(observed[:,k],t,.95)
        ref=theilslopes(predicted[:,k],t,.95)
        velocities[label]=dict(measured=float(x.slope),formal_ci95_arcsec_per_hour=[float(x.low_slope),float(x.high_slope)],
                               frozen_prediction=float(ref.slope))
        axs[0].plot(t,predicted[:,k],"-",label=f"{label} frozen")
        axs[0].scatter(t,observed[:,k],s=14,label=f"{label} measured")
    axs[0].set(xlabel="Hours from median UTC",ylabel="Moving source offset (arcsec)")
    axs[0].legend(ncols=2,fontsize=8)
    for k,label in enumerate(("East","North")):axs[1].scatter(t,(observed-predicted)[:,k],s=17,label=label)
    axs[1].axhline(0,color=".5",lw=.9)
    axs[1].set(xlabel="Hours from median UTC",ylabel="Observed − frozen (arcsec)")
    axs[1].legend()
    fig.savefig(a.out/"hsc_motion.png",dpi=160)
    plt.close(fig)
    fig,axs=plt.subplots(2,3,figsize=(8.0,5.7),layout="constrained")
    for j in range(2):
        subset=np.array([st[1:] for st in image[j::2]])
        for i,label in enumerate(("Science","Same-sky reference","Difference")):
            d=np.nanmedian(subset[:,i],axis=0)
            finite=d[np.isfinite(d)]
            axs[j,i].imshow(d,origin="lower",cmap="gray",extent=[-4.1,4.1,-4.1,4.1],
                           vmin=np.percentile(finite,10),vmax=np.percentile(finite,99.2))
            axs[j,i].plot(0,0,"+",color="#54c4e7",markersize=9)
            axs[j,i].set(xticks=[],yticks=[],title=label if j==0 else None)
            if i==0:axs[j,i].set_ylabel(f"Group {'AB'[j]}")
    fig.savefig(a.out/"hsc_holdout_stamps.png",dpi=164)
    plt.close(fig)
    report=dict(visits=len(rows),span_hours=float(np.ptp(t)),velocities_arcsec_per_hour=velocities)
    (a.out/"hsc_motion.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report)


if __name__=="__main__":
    main()
