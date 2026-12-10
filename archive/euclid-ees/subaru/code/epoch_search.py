"""Forced orbital-track imaging for a single night or an external known-object control."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter, map_coordinates

from search import (PX, SIGMA, TARGET_FWHM, determine_seeing, metadata, read_images, robust_sigma, zscore)
from vet import assess, X, Y


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--warps", type=Path, required=True)
    ap.add_argument("--tile", required=True)
    ap.add_argument("--ephemeris", type=Path, required=True)
    ap.add_argument("--night", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--major", type=float, default=37)
    ap.add_argument("--minor", type=float, default=3)
    ap.add_argument("--angle", type=float, default=23.5)
    a = ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    rows = sorted(metadata(a.warps)[a.tile].values(),key=lambda r:r["mjd_utc"])
    eph=[r for r in csv.DictReader(a.ephemeris.open()) if r["utc"].startswith(a.night)]
    t=Time([r["utc"] for r in eph],scale="utc").mjd
    orbit=CubicSpline(t,[[float(r[k]) for k in ("ra_deg","dec_deg")] for r in eph])
    ref=np.asarray(orbit(np.mean(t)))
    exp=max(r["exposure_s"] for r in rows if r["utc"].startswith(a.night))
    cube,ins=[],[]
    for row in rows:
        d,good,wcs=read_images(a.warps/a.tile/f'warp-{row["visit"]}.fits')
        if good.sum()<1000:
            continue
        sizes=determine_seeing(d,good)
        seeing=float(np.percentile(sizes,35)) if len(sizes)>=3 else .85
        if seeing>TARGET_FWHM:
            continue
        data=(d-np.median(d[good]))*10**((27-row["zp_ab"])/2.5)
        s=np.sqrt(TARGET_FWHM**2-seeing**2)/2.35482/PX
        if s>.15:
            data=gaussian_filter(np.where(good,data,0.),s)
            good=gaussian_filter(good.astype(np.float32),s)>.995
        if ins:
            np.testing.assert_allclose(wcs.pixel_to_world_values(20.,20.),
                                       ins[0][1].pixel_to_world_values(20.,20.),
                                       rtol=0,atol=2e-8)
        cube.append(np.where(good,data,np.nan))
        ins.append((row,wcs,seeing))
    cube=np.array(cube)
    times=np.array([r["mjd_utc"] for r,_,_ in ins])
    searched=np.array([r["utc"].startswith(a.night) and r["exposure_s"]==exp
                       and t[0] <= r["mjd_utc"] <= t[-1] for r,_,_ in ins])
    other_night=np.array([not r["utc"].startswith(a.night) for r,_,_ in ins])
    n_other=int(other_night.sum())
    wide=max(a.major+5,40)
    ew,nr=np.meshgrid(np.arange(-wide,wide+.1,.25), np.arange(-25,25.1,.25))
    theta=np.deg2rad(a.angle)
    major=ew*np.cos(theta)+nr*np.sin(theta)
    minor=-ew*np.sin(theta)+nr*np.cos(theta)
    ext=(abs(major)<=a.major)&(abs(minor)<=a.minor)
    grid=np.stack([ew,nr],axis=-1)
    scale=np.array([3600*np.cos(np.deg2rad(ref[1])),3600])
    ims=[]
    numer=np.zeros((3,*ew.shape))
    denom=np.zeros_like(numer)
    cover=np.zeros_like(numer,dtype=int)
    pervisit={}
    matched=[]
    for k in np.flatnonzero(searched):
        r,wc,seeing=ins[k]
        # Use distinct dates when available (known control). Otherwise use frames
        # separated by ≥85 min, enough to move ≥3.8 arcsec at the predicted rate.
        leave=other_night if n_other>=4 else np.abs(times-times[k])*1440>=85
        if leave.sum()<4:
            continue
        subset=cube[leave]
        template=np.nanmedian(subset,axis=0)
        template[np.isfinite(subset).sum(0)<4]=np.nan
        d=cube[k]-template
        good=np.isfinite(d)
        flux=4*np.pi*SIGMA**2*gaussian_filter(np.where(good,d,0.),SIGMA)
        good=gaussian_filter(good.astype(np.float32),SIGMA)>.995
        good[:12]=good[-12:]=False
        good[:,:12]=good[:,-12:]=False
        flux[~good]=np.nan
        noise=robust_sigma(flux)
        if not (noise>0 and good.sum()>1000):
            continue
        center=orbit(times[k])
        ra,dec=np.moveaxis(center+grid/scale,-1,0)
        xx,yy=wc.world_to_pixel_values(ra,dec)
        sample=map_coordinates(flux,[yy,xx],order=1,cval=np.nan,prefilter=False)
        m=np.isfinite(sample)
        matched.append(sample)
        seq=len(ims)%2+1
        for group in [0,seq]:
            numer[group]+=np.where(m,sample/noise**2,0)
            denom[group]+=m/noise**2
            cover[group]+=m
        ims.append((r,wc,center,d,cube[k],template))
        pervisit[r["visit"]]=dict(r,seeing_fwhm_arcsec=seeing,
                                 matched_filter_sigma_ab27=noise,template_visits=int(leave.sum()))
    snr=zscore(numer,denom)
    control=(~ext)&(cover[0]>=3)
    scat=np.array([max(1.,robust_sigma(z[control])) if control.any() else 1. for z in snr])
    z=snr/scat[:,None,None]
    eligible=ext&(cover[0]>=3)
    # Secondary, exploratory screen on physically plausible flux and independent exposure groups.
    flux = np.divide(numer[0],denom[0],where=denom[0]>0,out=np.zeros_like(numer[0]))
    photometric=(flux>=10**((27-25.35)/2.5))&(flux<=10**((27-23.35)/2.5))
    coherent=(cover[1]>=2)&(cover[2]>=2)&(z[1]>=2.5)&(z[2]>=2.5)&(z[0]>=6.5)
    passed=eligible&photometric&coherent
    median_flux = np.nanmedian(matched,axis=0) if matched else np.zeros_like(flux)
    median_ok = (median_flux>=10**((27-25.35)/2.5))&(median_flux<=10**((27-23.35)/2.5))
    balanced = passed & median_ok & (np.minimum(z[1],z[2])>.38*np.maximum(z[1],z[2]))
    choice=balanced if balanced.any() else passed if passed.any() else eligible
    raw_peak_index=np.unravel_index(np.argmax(np.where(eligible,z[0],-np.inf)),ew.shape)
    independent_peaks=[]
    for b in np.argsort(np.where(passed,z[0],-np.inf).ravel())[::-1]:
        ix=np.unravel_index(b,ew.shape)
        if not passed[ix]:
            break
        if any(np.linalg.norm(grid[ix]-q["offset_en_arcsec"])<1.7 for q in independent_peaks):
            continue
        independent_peaks.append(dict(offset_en_arcsec=grid[ix].tolist(),snr=z[:,ix[0],ix[1]].tolist(),
                                      visits=cover[:,ix[0],ix[1]].tolist(),
                                      median_flux_ab27=float(median_flux[ix]),balanced=bool(balanced[ix])))
    row=[]
    if choice.any():
        j=np.unravel_index(np.argmax(np.where(choice,z[0],-np.inf)),ew.shape)
        off=grid[j]
        for r,wc,center,d,science,temp in ims:
            xx,yy=wc.world_to_pixel_values(*(center+(np.stack([X,Y],axis=-1)+off)/scale).transpose(2,0,1))
            st=[map_coordinates(im,[yy,xx],order=1,cval=np.nan,prefilter=False) for im in (d,science,temp)]
            row.append((r,st))
        stamps=np.array([s for _,s in row])
        ts=np.array([r["mjd_utc"] for r,_ in row])
        measured, aligned=assess(stamps[:,0],ts) or (None,None)
        groups=[]
        for m in range(2):
            g=assess(stamps[m::2,0],ts[m::2])
            groups.append(g[0] if g else None)
        peak=dict(offset_en_arcsec=off.tolist(),local_snr=z[:,j[0],j[1]].tolist(),
                  contributing_visits=cover[:,j[0],j[1]].tolist(), measurement=measured,
                  independent_groups=groups,
                  other_grid_ge_peak=int((control&(z[0]>=z[0][j])).sum()),
                  control_with_same_screen_ge_peak=int((control&photometric&coherent&(z[0]>=z[0][j])).sum()),
                  exploratory_photometric_group_screen=bool(passed[j]),
                  raw_brightest_offset_en_arcsec=grid[raw_peak_index].tolist(),
                  raw_brightest_snr=float(z[0][raw_peak_index]),
                  controls_grid_points=int(control.sum()))
        if measured:
            mt=measured["effective_mjd_utc"]
            coord=orbit(mt)+(off+measured["offset_en_arcsec"])/scale
            measured.update(utc=Time(mt,format="mjd",scale="utc").isot,
                            ra_deg=float(coord[0]),dec_deg=float(coord[1]))
        fg,(ax,bx)=plt.subplots(1,2,figsize=(10.5,4.5),layout="constrained")
        mm=ax.imshow(np.ma.masked_where(cover[0]<3,z[0]),origin="lower",cmap="RdBu_r",vmin=-6,vmax=6,
                     extent=[ew.min(),ew.max(),nr.min(),nr.max()],aspect="equal")
        ax.contour(ew,nr,ext,levels=[.5],colors="k",linewidths=.65)
        ax.plot(*off,"kx")
        ax.set(xlabel="East offset (arcsec)",ylabel="North offset (arcsec)",title=f"{a.night} · track search")
        fg.colorbar(mm,ax=ax,shrink=.65,label="Empirical matched-filter score")
        if aligned is not None:
            bx.imshow(aligned,cmap="gray",origin="lower",extent=[-4.1,4.1,-4.1,4.1])
            bx.plot(0,0,"+",color="#55cbff")
        bx.set(xlabel="East (arcsec)",ylabel="North (arcsec)",title="Difference stack at peak")
        fg.savefig(a.out/"epoch.png",dpi=155)
    else:
        peak=None
    result=dict(night=a.night,template="other-date" if n_other>=4 else "time-separated by >=85 min",
                tiles=a.tile,all_r2_headers=len(rows),visits=pervisit,
                photometric_grid_major_halfwidth=a.major,photometric_grid_minor_halfwidth=a.minor,
                expected_origin_usable=int(cover[0, np.argmin(abs(nr[:,0])),np.argmin(abs(ew[0]))]),
                max_usable_visits=int(cover[0][ext].max()),eligible_grid_points=int(eligible.sum()),
                noise_scale=scat.tolist(),passing_screen_grid_points=int(passed.sum()),
                balanced_screen_grid_points=int(balanced.sum()), exploratory_peaks=independent_peaks,
                peak=peak)
    (a.out/"epoch.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="visits"},indent=2))


if __name__=="__main__":
    main()
