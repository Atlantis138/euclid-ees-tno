"""Independently examine multi-night peaks with per-visit science and difference stamps."""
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
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

from search import Corridor, NIGHTS, TARGET_FWHM, metadata, preprocess, robust_sigma

PIX = 0.2
OFFSETS = np.arange(-20, 21)*PIX
X, Y = np.meshgrid(OFFSETS, OFFSETS)


def assess(stamps, times):
    valid = np.isfinite(stamps)
    sig = np.array([robust_sigma(a[(X**2+Y**2)>2**2]) for a in stamps])
    use = (np.isfinite(sig)&(sig>0)&(valid[:,19:22,19:22].sum((1,2))==9))
    if not use.any():
        return None
    weight = np.zeros_like(stamps)
    weight[use] = valid[use]/sig[use,None,None]**2
    w = weight.sum(0)
    im = np.divide(np.nansum(weight*stamps,0),w,
                   where=w>0,out=np.full(w.shape,np.nan))
    m = np.isfinite(im)&(X**2+Y**2 < 2.0**2)
    def residual(p):
        x,y,amp,base,width = p
        return (amp*np.exp(-((X[m]-x)**2+(Y[m]-y)**2)/(2*width**2))+base-im[m])*np.sqrt(w[m])
    init = [0,0,max(1e-4,im[20,20]),0,TARGET_FWHM/2.355]
    r = least_squares(residual,init,bounds=([-1.1,-1.1,0,-np.inf,.28],
                                          [1.1,1.1,np.inf,np.inf,1.2]))
    par = r.x
    # Background scatter in an annulus estimates uncertainty at the realized image scale.
    coh = (X**2+Y**2 > 2**2)&(X**2+Y**2 < 3.9**2)
    local_sigma = robust_sigma(im[coh])
    flux = float(2*np.pi*par[2]*par[4]**2/0.168**2)
    return dict(offset_en_arcsec=par[:2].tolist(), flux_ab27=flux,
                mag_ab=float(27-2.5*np.log10(flux)) if flux>0 else None,
                fwhm_arcsec=float(par[4]*2.355), peak_snr_pixel=float(par[2]/local_sigma),
                effective_mjd_utc=float(np.average(times[use],weights=1/sig[use]**2)),
                used_visits=int(use.sum())), im


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--warps", type=Path, required=True)
    p.add_argument("--orbit", type=Path, required=True)
    p.add_argument("--search", type=Path, required=True)
    p.add_argument("--tiles", required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    orbit = json.loads(a.orbit.read_text())
    c = Corridor(orbit,.45)
    g = np.load(a.search)
    grid_xy = g["xy"]
    score = g["snr"]
    night_score = g["snr_per_night"]
    indexes = np.flatnonzero(g["passing"])
    positions = []
    for j in sorted(indexes,key=lambda j:-score[j]):
        if any(np.linalg.norm(grid_xy[j]-grid_xy[k])<3 for k in positions):
            continue
        positions.append(j)
    points = grid_xy[positions]
    offsets = np.stack([X,Y],axis=-1)
    all_stamps = defaultdict(dict)
    def capture(visit, tile, row, wc, science, template, diff):
        for i,point in enumerate(c.motion(points,row["mjd_utc"])):
            ra,dec = c.to_sky(point+offsets).transpose(2,0,1)
            x,y = wc.world_to_pixel_values(ra,dec)
            y0,x0=y[20,20],x[20,20]
            ny,nx=diff.shape
            edge=min(x0,nx-x0-1,y0,ny-y0-1)
            if edge<=10 or not np.isfinite(diff[round(y0),round(x0)]):
                continue
            old = all_stamps[i].get(visit)
            if old is not None and old[0]>=edge:
                continue
            stamps = [map_coordinates(img,[y,x],order=1,cval=np.nan,prefilter=False)
                      for img in (science,template,diff)]
            all_stamps[i][visit] = (edge,row,stamps)
    tiles = {k:v for k,v in metadata(a.warps).items()
             if any(k.startswith(x) for x in a.tiles.split(","))}
    preprocess(a.warps,tiles,capture=capture)
    out=[]
    for i, j in enumerate(positions):
        fig, axs=plt.subplots(len(NIGHTS),5,figsize=(12,7.6),layout="constrained")
        records=[]
        visits=[]
        for k,night in enumerate(NIGHTS):
            flags = [(v,r,im) for v,(_,r,im) in sorted(all_stamps[i].items()) if r["utc"].startswith(night)]
            if not flags:
                continue
            byvisit = np.array([im for _,_,im in flags])
            times = np.array([r["mjd_utc"] for _,r,_ in flags])
            result = assess(byvisit[:,2],times)
            if result is None:
                continue
            measured, aligned=result
            ktime=measured["effective_mjd_utc"]
            xy=c.motion(points[i:i+1],ktime)[0]+measured["offset_en_arcsec"]
            measured.update(night=night,utc=Time(ktime,format="mjd").isot,
                            ra_deg=float(c.to_sky(xy)[0]),dec_deg=float(c.to_sky(xy)[1]))
            groups=[]
            imgs=[np.nanmedian(byvisit[:,0],axis=0),np.nanmedian(byvisit[:,1],axis=0),aligned]
            for selector in [(np.arange(len(flags))//2)%2==m for m in [0,1]]:
                sub=assess(byvisit[selector,2],times[selector]) if selector.any() else None
                groups.append(sub[0] if sub else None)
                imgs.append(sub[1] if sub else np.full_like(aligned,np.nan))
            measured["groups"]=groups
            records.append(measured)
            for (v,r,_), im in zip(flags,byvisit[:,2]):
                # Fixed-position photometry based on the nightly PSF centroid, fit only amplitude and sky.
                x0,y0=measured["offset_en_arcsec"]
                width=measured["fwhm_arcsec"]/2.355
                psf=np.exp(-((X-x0)**2+(Y-y0)**2)/(2*width**2))
                good=np.isfinite(im)&(X**2+Y**2<2**2)
                if good.sum()<10:
                    continue
                A=np.stack([psf[good],np.ones(good.sum())],axis=1)
                amp, sky=np.linalg.lstsq(A,im[good],rcond=None)[0]
                visits.append(dict(visit=v, utc=r["utc"],flux_ab27=float(amp*2*np.pi*width**2/.168**2)))
            scale=np.nanpercentile(aligned,99)
            for ax,im,title in zip(axs[k],imgs,["Science","Static template","Difference",
                                                   "Difference A","Difference B"]):
                ax.imshow(im,cmap="gray",origin="lower",extent=[-4.1,4.1,-4.1,4.1],
                          vmin=-.3*scale,vmax=scale)
                ax.axhline(0,color="#55cbff",alpha=.50,linewidth=.55)
                ax.axvline(0,color="#55cbff",alpha=.50,linewidth=.55)
                ax.set(title=title if k==0 else None,xticks=[],yticks=[])
            axs[k,0].set(ylabel=night)
        sky=c.to_sky(points[i])
        out.append(dict(index=int(j),ref_radec_deg=sky.tolist(),discovery_snr=float(score[j]),
                        night_snr=night_score[:,j].tolist(),nights=records,visits=visits))
        fig.suptitle(f"HSC r2 · peak {i+1} · RA {sky[0]:.6f}°, Dec {sky[1]:+.6f}°",fontsize=14)
        fig.savefig(a.out/f"peak-{i+1}.png",dpi=155)
        plt.close(fig)
    (a.out/"vet.json").write_text(json.dumps(out,indent=2)+"\n")
    with (a.out/"subaru_astrometry.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["peak","utc","ra_deg","dec_deg","visits","mag_ab","fwhm_arcsec"])
        for i,r in enumerate(out,1):
            for n in r["nights"]:
                w.writerow([i,n["utc"],n["ra_deg"],n["dec_deg"],n["used_visits"],n["mag_ab"],n["fwhm_arcsec"]])
    print(json.dumps([{k:v for k,v in r.items() if k!="visits"} for r in out],indent=2))


if __name__=="__main__":
    main()
