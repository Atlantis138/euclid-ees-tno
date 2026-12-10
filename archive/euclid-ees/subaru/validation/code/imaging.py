"""Forced moving-source photometry on public DECam and MegaPrime science crops."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
from pathlib import Path
import re
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests
import sep
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

from frozen import ELLIPSE, SITE_FLOOR

TAP="https://datalab.noirlab.edu/tap/sync"
COLORS={"g":.65,"r":0.,"i":-.25,"z":-.4,"gri":0.}
warnings.filterwarnings("ignore",category=FITSFixedWarning)


def sigma(a):
    a=a[np.isfinite(a)]
    return float(1.4826*np.median(abs(a-np.median(a)))) if len(a) else np.nan


def static_catalog(rows, path):
    if path.exists():
        return np.load(path)
    anchors={}
    for r in rows:
        a,b=r["ra_deg"],r["dec_deg"]
        key=round(a/.12),round(b/.12)
        rad=(r["operational_major_arcsec"]+150)/3600
        anchors[key]=max(anchors.get(key,0.),min(rad,.17)+.098)
    boxes=[]
    for (i,j),d in anchors.items():
        a,b=i*.12,j*.12
        boxes.append(f"(ra BETWEEN {a-d:.6f} AND {a+d:.6f} AND dec BETWEEN {b-d:.6f} AND {b+d:.6f})")
    def batch(lst):
        q=("SELECT brickid,objid,ra,dec,flux_g,flux_r,flux_i,flux_z,type,shape_r "
           "FROM ls_dr10.tractor WHERE brick_primary=1 AND flux_r>0.28 AND ("+" OR ".join(lst)+")")
        r=requests.get(TAP,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=(12,100))
        r.raise_for_status()
        return list(csv.DictReader(io.StringIO(r.text)))
    with ThreadPoolExecutor(3) as pool:
        result=[x for some in pool.map(batch,[boxes[i:i+10] for i in range(0,len(boxes),10)]) for x in some]
    uniq={(r["brickid"],r["objid"]):r for r in result}
    names=("ra","dec","flux_g","flux_r","flux_i","flux_z","shape_r")
    tab=np.array([[float(r[k] or "nan") for k in names]+[float(r["type"].strip()=="PSF")]
                  for r in uniq.values()],dtype=float).reshape(-1,8)
    np.save(path,tab)
    return tab


def coordinates(row,radec):
    return (radec-[row["ra_deg"],row["dec_deg"]])*[3600*np.cos(np.deg2rad(row["dec_deg"])),3600]


def process(path,row,table,halo=False):
    with fits.open(path) as h:
        header=h["SCI"].header
        data=np.asarray(h["SCI"].data,dtype="f4")
        bad=(h["MASK"].data!=0)|~np.isfinite(data)
        if row["site"]=="cfht":
            bad |= data<=1
        w=WCS(header).celestial
        px=float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600)
        if bad.mean()>.98 or data.size<2000:
            return None,dict(file=path.name,error="no usable science pixels")
        fill=np.where(bad,np.median(data[~bad]),data).astype("f4")
        bg=sep.Background(fill,mask=bad,bw=64,bh=64)
        image=fill-bg.back()
        residual_scale=max(bg.globalrms,sigma(image[~bad]))
        try:
            stars=sep.extract(np.ascontiguousarray(image),12,err=residual_scale,mask=bad,minarea=6)
        except Exception as exc:
            if "pixel buffer full" not in str(exc):
                raise
            stars=sep.extract(np.ascontiguousarray(image),35,err=residual_scale,mask=bad,minarea=10)
        near=table[np.all(abs(coordinates(row,table[:,:2]))<max(data.shape)*px*.8+150,axis=1)]
        if len(near):
            pos=np.c_[w.world_to_pixel_values(near[:,0],near[:,1])]
            finite=np.isfinite(pos).all(1)
            near,pos=near[finite],pos[finite]
        else:
            pos=np.empty((0,2))
        ny,nx=data.shape
        m=(pos[:,0]>9)&(pos[:,0]<nx-10)&(pos[:,1]>9)&(pos[:,1]<ny-10)
        near,pos=near[m],pos[m]
        delta=np.zeros(2)
        seeing=float(header.get("FWHM",0))*px if row["site"]=="decam" else 0.
        if len(near) and len(stars):
            dist,ix=cKDTree(pos).query(np.c_[stars["x"],stars["y"]],distance_upper_bound=1.3/px)
            okay=np.flatnonzero(np.isfinite(dist)&(stars["flag"]==0)&(stars["b"]>.65*stars["a"]))
            if len(okay):
                okay=okay[near[ix[okay],-1]==1]
            if len(okay)>=3:
                sx,sy=stars["x"][okay],stars["y"][okay]
                delta=np.median(np.c_[sx,sy]-pos[ix[okay]],axis=0)
                sizes=2.35482*np.sqrt(stars["a"][okay]*stars["b"][okay])*px
                ok=(sizes>.40)&(sizes<2.8)
                if ok.sum()>=3:seeing=float(np.median(sizes[ok]))
        if not .4<seeing<3:
            seeing=1.05 if row["site"]=="cfht" else 1.2
        s=seeing/2.35482/px
        pos=pos+delta
        valid=gaussian_filter((~bad).astype("f4"),s)>.98
        edge=int(np.ceil(4*s+2))
        valid[:edge]=valid[-edge:]=False
        valid[:,:edge]=valid[:,-edge:]=False
        match=gaussian_filter(np.where(bad,0,image),s)*4*np.pi*s*s
        match[~valid]=np.nan
        flux_col=dict(g=2,r=3,i=4,z=5,gri=3)[row["band"]]
        local_seeing=seeing
        zp=zp_scatter=None
        n_ref=0

        if len(pos):
            counts=map_coordinates(match,pos.T[::-1],order=1,cval=np.nan,prefilter=False)
            flux=near[:,flux_col]
            mask=(near[:,-1]==1)&(flux>3)&(flux<240)&(counts>0)&np.isfinite(counts)
            sat=float(header.get("SATURATE",40000))
            central=map_coordinates(data,pos.T[::-1],order=1,cval=np.nan,prefilter=False)
            mask &= (central<sat*.7)
            mag=22.5-2.5*np.log10(np.maximum(flux,.001))
            n_ref=int(mask.sum())
            if n_ref>=3:
                zp_values=mag[mask]+2.5*np.log10(counts[mask])
                med=np.median(zp_values)
                keep=abs(zp_values-med)<.35
                if keep.sum()>=3:
                    zp=float(np.median(zp_values[keep]))
                    zp_scatter=sigma(zp_values[keep])
                    n_ref=int(keep.sum())
        if row["site"]=="subaru" and h[0].header.get("HSCZP"):
            zp=float(h[0].header["HSCZP"])
        std=sigma(match)
        if not np.isfinite(std) or std<=0:
            return None,dict(file=path.name,error="no usable matched-filter area")
        catalog_xy=coordinates(row,near[:,:2])
        screens=[]
        if len(catalog_xy):
            screens.append((cKDTree(catalog_xy),max(.95,.9*seeing)))
            if halo:
                for threshold,radius in [(2.5,1.6),(6.31,2.7),(25.1,3.8),(100.,5.5),(400.,8.)]:
                    q=near[:,3]>=threshold
                    if q.any():
                        screens.append((cKDTree(catalog_xy[q]),radius))
                q=near[:,6]>1.2
                if q.any():
                    screens.append((cKDTree(catalog_xy[q]),3.0))
        zp_equiv=zp-COLORS[row["band"]] if zp is not None else None
        detail=dict(file=path.name,source=row["source"],utc=row["utc"],band=row["band"],
                    pixel_arcsec=px,fwhm_arcsec=local_seeing,detector_area=list(data.shape),
                    zeropoint_ab=zp,zeropoint_scatter_mag=zp_scatter,reference_star_matches=n_ref,
                    matched_noise_counts=std,catalog_sources=len(near),
                    wcs_catalog_shift_pix=delta.tolist(),
                    five_sigma_r_equiv=zp_equiv-2.5*np.log10(5*std) if zp_equiv else None)
        return (row,w,match,std,zp_equiv,delta,screens,seeing,path),detail


def offsets(r, points, axis):
    cv=np.asarray(r["sky_cov_arcsec2"])+np.eye(2)*SITE_FLOOR**2
    val,vec=np.linalg.eigh(cv)
    e=vec[:,-1]
    if e@axis<0:
        e=-e
    n=np.array([-e[1],e[0]])
    return points[:,0,None]*np.sqrt(val[-1])*e+points[:,1,None]*np.sqrt(val[0])*n


def extract(frames, points, control=0., alt=None):
    scores={}
    for (r,w,m,noise,zp,shift,screens,_,_) in frames:
        displacement=offsets(r,points,[1.,0.])
        displacement[:,1]+=control
        if alt:
            displacement+=coordinates(r,np.array(r["alternate_radec_deg"][alt]))
        coords=np.array([r["ra_deg"],r["dec_deg"]])+displacement/[3600*np.cos(np.deg2rad(r["dec_deg"])),3600]
        x,y=w.world_to_pixel_values(*coords.T)
        x+=shift[0]
        y+=shift[1]
        f=map_coordinates(m,[y,x],order=1,cval=np.nan,prefilter=False)
        cover=np.isfinite(f)
        for tree,radius in screens:
            dist,_=tree.query(displacement)
            f[dist<radius]=np.nan
        # Scale points to expected r = 24.36 signal. Uncalibrated frames remain
        # valid coverage measurements and are excluded from calibrated stacking.
        expect=10**((zp-24.36)/2.5) if zp is not None else np.nan
        val=f/noise
        model=np.full(len(points),expect/noise,dtype=float)
        if r["source"] not in scores:
            scores[r["source"]]=(r,val,model,cover)
        else:
            prior=scores[r["source"]]
            fill=np.isfinite(val)&(~np.isfinite(prior[1])|~np.isfinite(prior[2]))
            scores[r["source"]]=(r,np.where(fill,val,prior[1]),
                                  np.where(fill,model,prior[2]),prior[3]|cover)
    return scores


def summarize(scores, n):
    weight=np.zeros((3,n))
    num=np.zeros_like(weight)
    count=np.zeros_like(weight,dtype=int)
    raw_count=np.zeros(n,dtype=int)
    for i,(r,z,model,covered) in enumerate(sorted(scores.values(),key=lambda a:a[0]["mjd_utc"])):
        raw_count+=covered
        valid=np.isfinite(z) & np.isfinite(model)
        count[0]+=valid
        count[1+i%2]+=valid
        w=np.where(valid,model,0.)
        f=np.where(valid,z,0.)
        for group in (0,1+i%2):
            num[group]+=f*w
            weight[group]+=w*w
    ss=np.sqrt(weight)
    z=np.divide(num,ss,out=np.zeros_like(num),where=ss>0)
    return dict(z=z,model_snr=ss,count=count,raw_count=raw_count)


def measure(group, frames, out, radius_cap):
    major=max(f[0]["operational_major_arcsec"] for f in frames)
    minor=max(f[0]["operational_minor_arcsec"] for f in frames)
    kept_major=min(major,radius_cap) if radius_cap else major
    xmax=ELLIPSE*kept_major/major
    nx=min(2401,2*int(np.ceil(kept_major/.40))+1)
    ny=min(251,max(13,2*int(np.ceil(minor/.18))+1))
    xs=np.linspace(-xmax,xmax,nx)
    ys=np.linspace(-ELLIPSE,ELLIPSE,ny)
    X,Y=np.meshgrid(xs,ys)
    points=np.c_[X.ravel(),Y.ravel()]
    main=np.linalg.norm(points,axis=1)<=ELLIPSE
    anchored=summarize(extract(frames,points),len(points))
    controls=[summarize(extract(frames,points,control=d),len(points)) for d in (-15.,-10.,-5.,5.,10.,15.)]
    background=np.concatenate([c["z"][0][main&(c["count"][0]>0)] for c in controls])
    m=float(np.median(background)) if len(background) else 0.
    sf=max(1.,sigma(background)) if len(background) else 1.
    nd=np.asarray(anchored["count"])
    scores=(anchored["z"]-m)/sf
    usable=main&(nd[0]>0)
    eligible=main&(nd[1]>0)&(nd[2]>0)
    scoremask=(scores[1]>=3)&(scores[2]>=3)&(scores[0]>=7)&eligible
    rng=np.random.default_rng(574)
    good=np.flatnonzero(main)
    use=rng.choice(good,min(5000,len(good)),replace=False)
    z=scores[:,use]+anchored["model_snr"][:,use]/sf
    hit=(z[0]>=7)&(z[1]>=3)&(z[2]>=3)&eligible[use]
    rec=dict(tested=len(use),pass_count=int(hit.sum()),
             usable_tested=int(usable[use].sum()),two_groups_tested=int(eligible[use].sum()),
             description="Unit r=24.36 flux added to matched samples, includes uncovered grid points")
    noise=anchored["model_snr"][0]
    finite=main&(noise>0)
    depth=24.36+2.5*np.log10(noise[finite]/(5*sf))
    def peak(allowed):
        if not allowed.any():
            return None
        j=int(np.argmax(np.where(allowed,scores[0],-np.inf)))
        return dict(index=j,uv=points[j].tolist(),snr=scores[:,j].tolist(),count=nd[:,j].tolist(),
                    modeled_r2436_snr=(anchored["model_snr"][:,j]/sf).tolist(),
                    r_equiv_mag=float(24.36-2.5*np.log10(anchored["z"][0,j]/noise[j]))
                    if anchored["z"][0,j]>0 else None)
    p=peak(eligible) or peak(usable)
    accepted=peak(scoremask)
    amplitude=np.divide(anchored["z"][0],noise,out=np.zeros(len(noise)),where=noise>0)
    photometric=scoremask&(amplitude>=10**(-.4))&(amplitude<=10**(.4))
    photometric_peak=peak(photometric)
    chosen=photometric_peak or accepted or p
    null_out=[]
    for d,c in zip((-15,-10,-5,5,10,15),controls):
        z=(c["z"]-m)/sf
        both=main&(c["count"][1]>0)&(c["count"][2]>0)
        null_out.append(dict(offset_north_arcsec=d,eligible=int(both.sum()),
                             joint_max=float(z[0][both].max()) if both.any() else None,
                             passing=int((both&(z[0]>=7)&(z[1]>=3)&(z[2]>=3)).sum())))
    stats=dict(group=group,science_crops=len(frames),distinct_exposures=len(set(f[0]["source"] for f in frames)),
               exposure_dates=sorted(set(f[0]["utc"][:10] for f in frames)),
               grid_in_ellipse=int(main.sum()),grid_with_science_pixels=int((main&(anchored["raw_count"]>0)).sum()),
               grid_with_calibrated_pixels=int(usable.sum()),grid_two_groups=int(eligible.sum()),
               depth_r_equiv_5sigma_quantiles=np.percentile(depth,[10,50,90]).tolist() if len(depth) else [],
               background_scale=sf,detectable_grid_points=int(scoremask.sum()),highest=chosen,
               threshold_peak=accepted,photometric_gate_peak=photometric_peak,
               photometric_passing_grid_points=int(photometric.sum()),
               capped_major_halfwidth_arcsec=kept_major,full_major_halfwidth_arcsec=major,
               controls=null_out,injections=rec)
    if chosen:
        pxy=points[chosen["index"]:chosen["index"]+1]
        vals=extract(frames,pxy)
        stats["peak_visits"]=[dict(source=r["source"],utc=r["utc"],snr=float(z[0]) if np.isfinite(z[0]) else None,
                                  exposure_center_ra_dec=[r["ra_deg"],r["dec_deg"]],
                                  roundtrack_offset_arcsec=offsets(r,pxy,[1.,0.])[0].tolist()) for r,z,_,_ in vals.values()]
    # Evaluate frozen alternatives at their central prediction with no re-fitting.
    alt_names=frames[0][0]["alternate_radec_deg"]
    stats["alternate_centers"]={}
    for k in alt_names:
        a=summarize(extract(frames,np.zeros((1,2)),alt=k),1)
        stats["alternate_centers"][k]=dict(snr=((a["z"][:,0]-m)/sf).tolist(),count=a["count"][:,0].tolist())
    fig,axs=plt.subplots(2,1,figsize=(9.2,6.2),layout="constrained")
    for ax,array,title,cmap in [
        (axs[0],nd[0],"Usable calibrated exposures","viridis"),
        (axs[1],scores[0],"Motion-aligned score","RdBu_r")]:
        img=np.ma.array(array.reshape(X.shape),mask=(~main).reshape(X.shape))
        kw={} if ax is axs[0] else dict(vmin=-7,vmax=7)
        im=ax.imshow(img,origin="lower",aspect="auto",extent=[xs[0],xs[-1],ys[0],ys[-1]],cmap=cmap,**kw)
        ax.set(xlabel="Major-axis offset (σ)",ylabel="Minor-axis offset (σ)",title=title)
        fig.colorbar(im,ax=ax,fraction=.035)
        ax.plot(0,0,"+",color="k",alpha=.75)
        if chosen:
            ax.plot(*chosen["uv"],"x",color="#f2ab24")
    fig.suptitle(group)
    fig.savefig(out/f"{group}.png",dpi=150)
    plt.close(fig)
    return stats


def exposures(site, path, work):
    if site=="decam":
        rows=json.loads((work/"jobs.json").read_text())
        for r in rows:
            d=r["image"]
            for f in (work/"frames").glob(r["key"]+"-*.fits"):
                yield f,dict(d,band=d["ifilter"].split()[0],source=r["key"])
    else:
        rows=json.loads(path.read_text())
        for r in rows:
            key=r["productID"]
            for f in work.glob(key+"-*.fits"):
                yield f,dict(r,band=r["energy_bandpassName"].split(".")[0],source=key)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--site",choices=["decam","cfht","subaru"],required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--predictions",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--bands",nargs="+",help="Limit analyses to specific optical bands")
    p.add_argument("--halo-mask",action="store_true",help="Extend static masks around bright and extended objects")
    p.add_argument("--radius-cap",type=float,help="Crop the searched major axis for shallow early-epoch coverage")
    a=p.parse_args()
    pairs=[(path,row) for path,row in exposures(a.site,a.predictions,a.work)
           if not a.bands or row["band"] in a.bands]
    print("Processing images",len(pairs),flush=True)
    if not pairs:
        raise ValueError("No science images to search")
    a.out.mkdir(parents=True,exist_ok=True)
    table=static_catalog([r for _,r in pairs],a.out/"static_catalog.npy")
    rows=[]
    grouped=defaultdict(list)
    for path,row in pairs:
        try:
            item,detail=process(path,row,table,halo=a.halo_mask)
        except (ValueError,IndexError,KeyError,RuntimeError) as e:
            item,detail=None,dict(file=path.name,error=type(e).__name__)
        rows.append(detail)
        if item is not None:
            year=row["utc"][:4]
            tag="jan" if a.site=="decam" and row["utc"][5:7] in ("01","02") else "season"
            group=f"{a.site}-{year}-{tag}"
            grouped[group].append(item)
            if row["band"]=="r":
                grouped[group+"-r"].append(item)
    result={}
    for group,frames in grouped.items():
        result[group]=measure(group,frames,a.out,a.radius_cap)
        print(group,{k:v for k,v in result[group].items() if k not in ("controls","peak_visits","alternate_centers")},flush=True)
    (a.out/"imaging.json").write_text(json.dumps(result,indent=2)+"\n")
    (a.out/"calibration.json").write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    main()
