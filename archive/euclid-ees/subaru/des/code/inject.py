"""Inject synthetic moving sources in individual DES science pixels."""
import argparse
import json
from pathlib import Path
import tempfile

from astropy.io import fits
import numpy as np

from scan import REFERENCE_MAG, evaluator, exposures, offsets, prepare, score


def add_source(data,x,y,flux,width):
    half=int(np.ceil(5*width))
    ny,nx=data.shape
    if not np.isfinite(x+y) or x<half or x>=nx-half or y<half or y>=ny-half:
        return
    ix,iy=int(round(x)),int(round(y))
    xx,yy=np.meshgrid(np.arange(ix-half,ix+half+1),np.arange(iy-half,iy+half+1))
    model=np.exp(-.5*((xx-x)**2+(yy-y)**2)/width**2)
    data[iy-half:iy+half+1,ix-half:ix+half+1]+=flux*model/model.sum()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--analysis",type=Path,required=True)
    p.add_argument("--year",required=True)
    a=p.parse_args()
    s=json.loads((a.analysis/"scan.json").read_text())
    grid=np.load(a.analysis/"grid.npz")
    pts=grid["points"]
    calibrated=grid["two_nights"]
    window=grid["inside"]
    inputs=[(f,r) for f,r in exposures("decam",None,a.work) if r["utc"].startswith(a.year)]
    cat=np.load(a.analysis/"reference.npy")
    frames,_=prepare(inputs,cat)
    ref=max(f[0]["operational_major_arcsec"] for f in frames)
    stretch=np.array([ref,max(f[0]["operational_minor_arcsec"] for f in frames)])/3.44
    rng=np.random.default_rng(118574)
    eligible=np.flatnonzero(window)
    selected=[]
    for k in rng.permutation(eligible):
        if s["best_peaks"] and np.linalg.norm((pts[k]-s["best_peaks"][0]["uv_sigma"])*stretch)<4:
            continue
        if any(np.linalg.norm((pts[k]-pts[j])*stretch)<5 for j in selected):
            continue
        selected.append(int(k))
        if len(selected)>=38:
            break
    points=pts[selected]
    mag=np.array(([24.36,24.9]*len(selected))[:len(selected)])
    cent=(s["empirical_joints"][0],np.array(s["empirical_by_night"][0]))
    sci=(s["empirical_joints"][1],np.array(s["empirical_by_night"][1]))
    with tempfile.TemporaryDirectory(prefix="des-inject-",dir=a.work) as tmp:
        altered=[]
        for frame in frames:
            r,w,match,std,zp,shift,tree,seeing,fn=frame
            if zp is None:
                altered.append(frame)
                continue
            e=offsets(r,points,[1,0])
            ra=r["ra_deg"]+e[:,0]/(3600*np.cos(np.deg2rad(r["dec_deg"])))
            dec=r["dec_deg"]+e[:,1]/3600
            x,y=w.world_to_pixel_values(ra,dec)
            px=float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600)
            target=Path(tmp)/fn.name
            with fits.open(fn,memmap=False) as h:
                for u,v,m in zip(x,y,mag):
                    intensity=10**((zp-m)/2.5)
                    add_source(h["SCI"].data,u+shift[0],v+shift[1],intensity,seeing/2.35482/px)
                h.writeto(target)
            prepared,_=prepare([(target,r)],cat)
            altered.extend(prepared)
            target.unlink()
        model=score(altered,points)
        joint,nz,snr,phot,_=evaluator(model,cent,sci,np.ones(len(points),dtype=bool))
        b=evaluator(score(frames,points),cent,sci,np.ones(len(points),dtype=bool))[0]
    result={}
    for m in sorted(set(mag)):
        idx=mag==m
        two=calibrated[selected]&idx
        result[str(m)]=dict(injected=int(idx.sum()),two_nights=int(two.sum()),
            pass_snr=int((idx&snr).sum()),pass_snr_and_flux=int((idx&phot).sum()),
            pass_snr_in_two_nights=int((two&snr).sum()),
            median_delta_snr=float(np.median((joint-b)[idx])))
    report=dict(year=a.year,effect="Gaussian sources added before background, WCS interpolation and filtering",
                strata=result,positions=[dict(grid_index=int(j),mag=float(m),passes=bool(p),
                joint_snr=float(z),night_snr=n.tolist()) for j,m,p,z,n in zip(selected,mag,phot,joint,nz.T)])
    (a.analysis/"pixel_injection.json").write_text(json.dumps(report,indent=2)+"\n")
    print(result)


if __name__=="__main__":
    main()
