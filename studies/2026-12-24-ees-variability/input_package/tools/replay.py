"""Offline regression check, using original pilot geometry. No network."""
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import chi2
from astropy.stats import sigma_clipped_stats
ROOT=Path(__file__).resolve().parents[1]
def aperture(cube,meta,radius):
    im,err,flags=cube
    valid=((flags.astype('int64')&~(1<<24))==0)&np.isfinite(im+err)&(err>0)
    yy,xx=np.indices(im.shape);u=xx-meta[0];v=yy-meta[1]
    d=np.hypot(u,v);p=(d<radius+.73)
    sub=(np.arange(10)+.5)/10-.5
    w=(((u[p,None,None]+sub[None,:,None])**2+(v[p,None,None]+sub[None,None,:])**2)<radius**2).mean((1,2))
    bg=(d>=6)&(d<=12)&valid
    if bg.sum()<50 or min(meta[0],meta[1],im.shape[1]-1-meta[0],im.shape[0]-1-meta[1])<=5:
        return 'edge_or_background',None,None
    if np.any((w>0)&~valid[p]):return 'masked',None,None
    _,md,std=sigma_clipped_stats(im[bg],sigma=2.8,maxiters=5)
    flux=np.sum((im[p][w>0]-md)*w[w>0])*meta[2]
    sigma=meta[2]*np.sqrt(np.sum((w[w>0]*err[p][w>0])**2)+np.pi/2*(std*w.sum())**2/bg.sum())
    if not np.isfinite(flux+sigma) or sigma<=0:return 'invalid',None,None
    return 'ok',flux,sigma

def main():
    grouped=defaultdict(list)
    with np.load(ROOT/'checks/pilot_stamps.npz',allow_pickle=False) as d:
        keys=sorted(x[:-5] for x in d if x.endswith('_cube'))
        assert len(keys)==39
        for key in keys:
            n,v,_=key.split('_')
            status,f,e=aperture(d[key+'_cube'],d[key+'_meta'],2.5)
            if status=='ok':grouped[n,v].append((f,e))
    for n,N,V,expected in [('P1-112',21,9,.08055593),('P1-338',13,5,.30427384)]:
        series=[];used=0
        for (obj,vis),rows in grouped.items():
            if obj!=n:continue
            used+=len(rows)
            f,s=np.asarray(rows).T
            w=1/s**2
            series.append((np.average(f,weights=w),1/np.sqrt(w.sum())))
        f,s=np.asarray(series).T
        q=np.sum(((f-np.average(f,weights=1/s**2))/s)**2)
        p=chi2.sf(q,len(series)-1)
        print(n,used,'frames,',len(series),'visits, nominal p:',p)
        assert used==N and len(series)==V and abs(p-expected)<2e-5
    print('PASS. Historical check only. No calibrated significance.')
if __name__=='__main__':main()
