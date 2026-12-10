"""Measure and inspect DES peaks using independent static-sky image comparisons."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import io
import json
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from scan import COLORS, exposures, prepare, sigma

PIX=.2
AX=np.arange(-60,61)*PIX
X,Y=np.meshgrid(AX,AX)
CENTER=len(AX)//2
R=np.hypot(X,Y)


def resample(wcs, image, ra, dec, shift=None):
    u,v=wcs.world_to_pixel_values(ra+X/(3600*np.cos(np.deg2rad(dec))),dec+Y/3600)
    if shift is not None:
        u,v=u+shift[0],v+shift[1]
    return map_coordinates(image,[v,u],order=1,mode="constant",cval=np.nan,prefilter=False)


def legacy(ra,dec,band):
    with requests.Session() as client:
        retry=Retry(total=2,backoff_factor=.7,status_forcelist=(429,500,502,503,504))
        client.mount("https://",HTTPAdapter(max_retries=retry))
        r=client.get("https://www.legacysurvey.org/viewer/fits-cutout",
                     params=dict(ra=round(ra,3),dec=round(dec,3),layer="ls-dr10",bands=band,pixscale=PIX,size=161),
                     timeout=(8,20))
    r.raise_for_status()
    with fits.open(io.BytesIO(r.content)) as h:
        d=np.squeeze(h[0].data)
        if d.ndim!=2 or not np.isfinite(d).any():
            raise ValueError("empty Legacy data")
        return resample(WCS(h[0].header).celestial,d,ra,dec)


def smooth(im, old, new):
    width=np.sqrt(max(0,new**2-old**2))/2.35482/PIX
    if width<.12:return im.copy()
    finite=np.isfinite(im)
    d=gaussian_filter(np.nan_to_num(im),width)
    d[gaussian_filter(finite.astype(float),width)<.985]=np.nan
    return d


def photometry(im, seeing, *, centroid=True):
    if seeing<=0:return None
    width=seeing/2.35482
    sky=(R>4)&(R<10)&np.isfinite(im)
    scatter=sigma(im[sky])
    usable=(R<2.6)&np.isfinite(im)
    if not np.isfinite(scatter) or scatter<=0 or usable.sum()<65:return None
    xi,yi,z=X[usable],Y[usable],im[usable]
    area=2*np.pi*width**2/PIX**2

    def calculate(x,y):
        g=np.exp(-.5*((xi-x)**2+(yi-y)**2)/width**2)
        matrix=np.c_[g,np.ones(len(g)),xi,yi]
        coeff,*_=np.linalg.lstsq(matrix,z,rcond=None)
        return coeff,matrix@coeff
    if centroid:
        f=least_squares(lambda t:(calculate(*t)[1]-z)/scatter,[0.,0.],
                        bounds=([-.82,-.82],[.82,.82]),loss="soft_l1",f_scale=2.)
        dx,dy=f.x
    else:
        dx,dy=0.,0.
    co,model=calculate(dx,dy)
    flux=co[0]*area
    # Local empirical noise from a PSF filter applied throughout the same stamp.
    s=seeing/2.35482/PIX
    raw=gaussian_filter(np.nan_to_num(im-np.nanmedian(im[sky])),s)*4*np.pi*s*s
    noise=sigma(raw[sky])
    return dict(dx=float(dx),dy=float(dy),flux_scale27=float(flux),
                r_equiv=float(27-2.5*np.log10(flux)) if flux>0 else None,
                stamp_aperture_noise=float(noise),local_flux_snr=float(flux/noise) if noise>0 else None,
                fit_pixels=int(usable.sum()),background_residual_mad=sigma(z-model))


def one_exposure(frame,visit):
    row,w,img,std,zp,shift,tree,seeing,path=frame
    if zp is None:return None
    ra,dec=visit["trial_radec_deg"]
    pixel=float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600)
    with fits.open(path) as h:
        d=np.asarray(h["SCI"].data,dtype="f4")
        valid=(h["MASK"].data==0)&np.isfinite(d)
        if row["site"]=="cfht":valid &= d>1
        direct=resample(w,np.where(valid,d,np.nan),ra,dec,shift)
    if not np.isfinite(direct[CENTER-4:CENTER+5,CENTER-4:CENTER+5]).all():
        return None
    scale=10**((27-zp)/2.5)*(PIX/pixel)**2
    direct=(direct-np.nanmedian(direct))*scale
    return dict(path=path.name,ra=ra,dec=dec,direct=direct,pixel=pixel,seeing=seeing,
                utc=row["utc"],band=row["band"],key=row["source"],site=row["site"],
                ideal_orig_scatter=float(std*10**((27-zp)/2.5)),
                own_fit=photometry(direct,seeing), fixed_direct=photometry(direct,seeing,centroid=False),
                total_pixels=int(np.isfinite(direct).sum()))


def evaluate(row, fwhm=1.62):
    ra,dec=row["ra"],row["dec"]
    band=row["band"]
    template_band='r' if band=='gri' else band
    direct=row["direct"]
    row["raw_astrometry"]=None
    rawfit=row["own_fit"]
    if rawfit:
        row["raw_astrometry"]=[ra+rawfit["dx"]/(3600*np.cos(np.deg2rad(dec))),dec+rawfit["dy"]/3600]
    row["legacy"]=None
    row["residual"]=None
    if row["seeing"]>fwhm:
        row["legacy_error"]="Science seeing exceeds common FWHM"
        return row
    try:
        back=legacy(ra,dec,template_band)
    except (requests.RequestException,ValueError,OSError) as e:
        row["legacy_error"]=type(e).__name__
        if isinstance(e,requests.HTTPError):row["legacy_http"]=e.response.status_code
        return row
    if np.isfinite(back).sum()<2000:
        return row
    z=10**((27-22.5+COLORS[band])/2.5)
    back=(back-np.nanmedian(back))*z
    row["legacy"]=back
    row["legacy_band"]=template_band
    s1=smooth(direct,row["seeing"],fwhm)
    row["template_trials"]={}
    for psf in (1.,1.2,1.4):
        s2=smooth(back,psf,fwhm)
        diff=s1-s2
        row["template_trials"][str(psf)]=dict(static_flux=photometry(s2,fwhm,centroid=False),
                                            difference=photometry(diff,fwhm),
                                            fixed_difference=photometry(diff,fwhm,centroid=False))
        if psf==1.2:row["residual"]=diff
    return row


def draw_stacks(result, fwhm, out):
    selected=[r for r in result if r['residual'] is not None and
              (r['template_trials']['1.2']['fixed_difference'] or {}).get('stamp_aperture_noise',0)>0]
    if not selected:
        return {}
    nights=sorted({r['utc'][:10] for r in selected})
    groups={'all': selected, 'odd nights': [r for r in selected if nights.index(r['utc'][:10])%2==0],
            'even nights': [r for r in selected if nights.index(r['utc'][:10])%2==1]}
    f,axes=plt.subplots(len(groups),2,figsize=(6.4,7.5),squeeze=False,layout='constrained')
    summary={}
    for (label,rows),aa in zip(groups.items(),axes):
        if not rows:
            continue
        weights=1/np.array([r['template_trials']['1.2']['fixed_difference']['stamp_aperture_noise']
                            for r in rows])**2
        summary[label]={'exposures':[r['key'] for r in rows]}
        for key,data,ax in zip(('science','difference'),
                   ([smooth(r['direct'],r['seeing'],fwhm) for r in rows],[r['residual'] for r in rows]),aa):
            cube=np.asarray(data)
            weight=np.sum(weights[:,None,None]*np.isfinite(cube),axis=0)
            stack=np.divide(np.nansum(cube*weights[:,None,None],axis=0),weight,
                            out=np.full_like(cube[0],np.nan),where=weight>0)
            summary[label][key]=photometry(stack,fwhm,centroid=False)
            m=sigma(stack[(R>3)&(R<8)])
            ax.imshow(stack,origin='lower',cmap='gray',extent=[AX.min(),AX.max(),AX.min(),AX.max()],
                      vmin=-2*m,vmax=5*m)
            ax.plot(0,0,'+',color='#5bd3f7',markersize=7)
            ax.set(xlim=(-4,4),ylim=(-4,4),xticks=[],yticks=[],title=f'{label} · {key}')
    f.savefig(out/'stacks.png',dpi=155)
    plt.close(f)
    return summary


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--analysis",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--year",required=True)
    p.add_argument("--site",choices=("decam","cfht"),default="decam")
    p.add_argument("--predictions",type=Path)
    p.add_argument("--cfht-header",action="store_true")
    p.add_argument("--candidate",type=int,default=0)
    p.add_argument("--ungated",action="store_true")
    p.add_argument("--peak-file",type=Path,help="Use a trajectory predicted from a held-out fit")
    p.add_argument("--catalog",type=Path,help="Use a previously generated stellar reference catalog")
    p.add_argument("--common-fwhm",type=float,default=1.62)
    p.add_argument("--stack",action="store_true")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.peak_file:
        peak=json.loads(a.peak_file.read_text())
    else:
        stat=json.loads((a.analysis/"scan.json").read_text())
        key="best_peaks" if a.ungated or not stat["passing_peaks"] else "passing_peaks"
        peak=stat[key][a.candidate]
    point={v["exposure"]:v for v in peak["visits"] if v["geometric_pixel"]}
    inputs=[(f,r) for f,r in exposures(a.site,a.predictions,a.work) if r["source"] in point]
    catalog=np.load(a.catalog or a.analysis/"reference.npy")
    frames,_=prepare(inputs,catalog,cfht_header=a.cfht_header)
    items={}
    for frame in frames:
        key=frame[0]["source"]
        d=one_exposure(frame,point[key])
        if d and (key not in items or d["total_pixels"]>items[key]["total_pixels"]):
            items[key]=d
    with ThreadPoolExecutor(4) as pool:
        result=list(pool.map(lambda r:evaluate(r,a.common_fwhm),sorted(items.values(),key=lambda a:a["utc"])))
    if not result:
        (a.out/"measurements.json").write_text(json.dumps(dict(input=peak,measurements=[]),indent=2)+"\n")
        print("No usable science stamps at the specified positions",flush=True)
        return
    f,axes=plt.subplots(len(result),3,figsize=(8.6,2.65*len(result)),squeeze=False,layout="constrained")
    for i,r in enumerate(result):
        for j,im in enumerate((r["direct"],r["legacy"],r["residual"])):
            if im is not None:
                mask=R<5.0
                m=sigma(im[mask])
                axes[i,j].imshow(im,origin="lower",cmap="gray",extent=[AX.min(),AX.max(),AX.min(),AX.max()],
                                 vmin=-2*m,vmax=5*m)
            axes[i,j].plot(0,0,"+",color="#5bd3f7",markersize=7)
            axes[i,j].set(xlim=(-4,4),ylim=(-4,4),xticks=[],yticks=[],
                          title=("Science","Legacy template","PSF-matched difference")[j] if i==0 else None)
        axes[i,0].set_ylabel(r["utc"][:10]+" "+r["band"],fontsize=9)
    f.savefig(a.out/"stamps.png",dpi=155)
    plt.close(f)
    stacked=draw_stacks(result,a.common_fwhm,a.out) if a.stack else {}
    for d in result:
        for k in ("direct","legacy","residual"):d.pop(k)
    (a.out/"measurements.json").write_text(json.dumps(dict(input=peak,measurements=result,stacks=stacked),indent=2)+"\n")
    for r in result:
        print(r["key"],r["own_fit"],r.get("template_trials",{}).get("1.2"),flush=True)


if __name__=="__main__":
    main()
