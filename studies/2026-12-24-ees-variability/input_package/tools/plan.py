"""Regenerate a *geometric* search list using only CSV astrometry.
No photometry, no network. A sky coordinate is a starting point, not a detection.
Usage (at package root): python tools/plan.py --out run/plan.csv
"""
from pathlib import Path
from collections import defaultdict,Counter
from datetime import datetime
import argparse, json, csv
import numpy as np
from astropy.coordinates import get_sun
from astropy.time import Time

BASE=Path(__file__).resolve().parents[1]/'data'
NX,NY=2048,2066
def data(name):
    with open(BASE/name) as f:return list(csv.DictReader(f))
def mjd(t):return datetime.fromisoformat(t.replace('Z','+00:00')).timestamp()/86400+40587

def apparent_path(rows):
    # GCRS projected anti-solar acceleration axis. The 40 AU scale is
    # a location *seed* in poorly constrained cases, never a fitted orbit.
    t=np.array([mjd(r['utc']) for r in rows])
    t0=t.mean()
    h=(t-t0)*24
    xy=np.array([[r['ra_deg'],r['dec_deg']] for r in rows],float)
    rd=xy.mean(axis=0);a,d=np.radians(rd)
    scale=np.array([np.cos(d),1.])*3600
    pos=(xy-rd)*scale
    sun=get_sun(Time(t0,format='mjd',scale='utc')).cartesian.xyz.value
    east=np.array([-np.sin(a),np.cos(a),0])
    north=np.array([-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)])
    g=-np.array([east@sun,north@sun])/np.linalg.norm(sun)
    # 0.1066 arcsec h^-2 AU near quadrature, as in the Phase 1 approximation.
    direction=.1066*g
    # Fit angular position and rate, then fit inverse distance with a weak
    # regularizer purely to keep the download footprints well centred.
    L=np.c_[np.ones_like(h),h]
    B=h[:,None]**2*direction/2
    sig=np.array([[r['rmsRA_as'],r['rmsDec_as']] for r in rows],float)
    sig=np.hypot(sig,0.010)
    X=np.zeros((2*len(h)+1,5))
    X[:-1:2,0:2]=L;X[1:-1:2,2:4]=L;X[:-1,4]=B.ravel()
    X[:-1]/=sig.reshape(-1,1)
    X[-1,4]=1/.015
    y=np.r_[(pos/sig).ravel(),.025/.015]
    fit=np.linalg.lstsq(X,y,rcond=None)[0]
    def path(t):
        z=(t-t0)*24
        offset=fit[0:4:2]+fit[1:4:2]*z+.5*direction*fit[4]*z*z
        return rd+offset/scale
    res=max(np.linalg.norm((path(q)-p)*scale) for q,p in zip(t,xy))
    return path,res

def project(coord,ra,dec):
    a0,d0,pa=coord
    a,b,c,p=np.deg2rad([ra-a0,dec,d0,pa])
    z=np.sin(c)*np.sin(b)+np.cos(c)*np.cos(b)*np.cos(a)
    u=np.cos(b)*np.sin(a)/z
    v=(np.cos(c)*np.sin(b)-np.sin(c)*np.cos(b)*np.cos(a))/z
    return np.rad2deg([u*np.sin(p)+v*np.cos(p),u*np.cos(p)-v*np.sin(p)])*36000

def make():
    with open(BASE/'inv.json') as f:inventory=json.load(f)
    with open(BASE/'geom.json') as f:geo={(str(o),int(i)):(r,d,p) for o,i,r,d,p,*_ in json.load(f)}
    frames={(o,int(f['seq'])+1):f for o,ff in inventory.items() for f in ff}
    assert set(frames)==set(geo) and len(frames)==593
    times={k:f['mjd']+(f['exp']/2+9.64)/86400 for k,f in frames.items()}
    groups=defaultdict(list);cal=defaultdict(list)
    for r in data('positions.csv'):
        groups[r['target']].append(r)
        if len(r['dithers'])!=1 or r['batch']!='A':continue
        k=(r['visit'],int(r['dithers']))
        u,v=project(geo[k],float(r['ra_deg']),float(r['dec_deg']))
        cal[int(r['quad1'])].append([u,v,int(r['x0']),int(r['y0'])])
    transforms=[]
    for q in range(1,145):
        pts=np.asarray(cal[q])
        transforms.append(np.linalg.lstsq(np.c_[pts[:,:2],np.ones(len(pts))],pts[:,2:],rcond=None)[0])
    transforms=np.asarray(transforms)
    for entry in data('targets.csv'):
        n=entry['target'];rows=groups[n]
        path,res=apparent_path(rows)
        reported={r['visit'] for r in rows}
        old=set(entry['phase1_detected_visits'].split('|'))
        origin={}
        for r in rows:
            for i in r['dithers']:
                k=(r['visit'],int(i))
                assert k not in origin
                origin[k]=r
        t0,t1=mjd(entry['start_utc']),mjd(entry['end_utc'])
        for k,t in sorted(times.items()):
            o,i=k
            if not (t0-1.1 < t < t1+1.1 or o in old or k in origin): continue
            ra,de=path(t);u,v=project(geo[k],ra,de)
            xy=np.array([u,v,1.])@transforms
            margin=np.minimum(xy,[NX-1,NY-1]-xy).min(axis=1)
            best=np.argsort(-margin)
            r=origin.pop(k,None)
            single=r is not None and len(r['dithers'])==1
            q=int(r['quad1'])-1 if single else int(best[0])
            if margin[q]<-40 and r is None: continue
            alt=int(next(j for j in best if j!=q))
            yield [n,entry['batch'],entry['role'],o,i,round(t,9),round(ra,9),round(de,9),
                   q+1,alt+1,*np.round(xy[q]).astype(int),round(float(margin[q]),1),round(float(margin[alt]),1),
                   int(o in reported),int(o in old),'single' if single else ('stack_member' if r else 'unlisted'),
                   r['id'] if r else '',round(float(max(0.,t0-t,t-t1)*24),4),round(float(res),5),frames[k]['file']]
        assert not origin
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path('run/plan.csv'))
    a=ap.parse_args();a.out.parent.mkdir(parents=True,exist_ok=True)
    header='target batch role visit dither mid_mjd_utc approx_ra_deg approx_dec_deg guess_quad_1based alt_quad_1based guess_x0 guess_y0 approx_edge_px alt_edge_px reported_visit phase1_detected_visit origin pos_id extrap_hours max_resid_as vis_file'.split()
    result=list(make())
    with open(a.out,'w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(result)
    for b in ('A','B'):
        rs=[r for r in result if r[1]==b]
        print(b,len(rs),Counter(r[16] for r in rs),'estimated interior',sum(r[12]>5 for r in rs),'possible new visits',len({(r[0],r[3]) for r in rs if not r[14] and r[12]>5}))
