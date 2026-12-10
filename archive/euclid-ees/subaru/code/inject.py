"""Inject moving Gaussian sources in the real HSC warp pixels before differencing."""
import argparse
import json
from pathlib import Path

import numpy as np

from search import Corridor, NIGHTS, PX, metadata, preprocess, scan, zscore


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--warps",type=Path,required=True)
    ap.add_argument("--orbit",type=Path,required=True)
    ap.add_argument("--search",type=Path,required=True)
    ap.add_argument("--grid",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    base=json.loads(args.search.read_text())
    orbit=Corridor(json.loads(args.orbit.read_text()),base["grid_step_arcsec"])
    g=np.load(args.grid)
    points=g["xy"]
    rng=np.random.default_rng(57491)
    valid=np.flatnonzero(g["valid"])
    accepted=[]
    candidate=points[base["passing_peaks"][0]["index"]]
    for i in rng.permutation(valid):
        if np.linalg.norm(points[i]-candidate)<16:
            continue
        if any(np.linalg.norm(points[i]-points[j])<12 for j in accepted):
            continue
        accepted.append(i)
        if len(accepted)>=80:
            break
    n=len(accepted)
    positions=points[accepted]
    mags=np.array(([24.36,25.0]*n)[:n])
    flux=10**((27-mags)/2.5)

    def add(image, wc, visit, width):
        if visit["utc"][:10] not in NIGHTS:
            return
        # Avoid two near-identical source positions over neighboring trails.
        p=orbit.motion(positions,visit["mjd_utc"])
        x,y=wc.world_to_pixel_values(*orbit.to_sky(p).T)
        ny,nx=image.shape
        sigma=width/2.35482/PX
        r=int(np.ceil(4*sigma))
        for u,v,f in zip(x,y,flux):
            if not (r<u<nx-r-1 and r<v<ny-r-1):
                continue
            ix,iy=round(u),round(v)
            xx,yy=np.meshgrid(np.arange(ix-r,ix+r+1),np.arange(iy-r,iy+r+1))
            q=np.exp(-((xx-u)**2+(yy-v)**2)/(2*sigma**2))
            image[iy-r:iy+r+1,ix-r:ix+r+1]+=f*q/q.sum()

    tiles={k:v for k,v in metadata(args.warps).items() if k in base["tiles"]}
    maps=preprocess(args.warps,tiles,inject=add)
    s,w,nvis,*_=scan(maps,orbit,positions)
    z=zscore(s,w)/np.array(base["nominal_per_night_noise_floor"])[:,None]
    joint=zscore(s.sum(0),w.sum(0))/base["joint_noise_floor"]
    success=(joint>=7)&(((z>=4)&(nvis>=3)).sum(0)>=2)
    result={}
    for mag in sorted(set(mags)):
        sel=mags==mag
        result[str(mag)]=dict(recovered=int(success[sel].sum()),tested=int(sel.sum()),
                              median_joint_snr=float(np.median(joint[sel])))
    args.out.write_text(json.dumps(dict(by_mag=result,
        injections=[dict(index=int(i), mag=float(m), recovered=bool(k), snr=float(s), nvis=nv.tolist())
                    for i,m,k,s,nv in zip(accepted,mags,success,joint,nvis.T)]),indent=2)+"\n")
    print(result)


if __name__=="__main__":
    main()
