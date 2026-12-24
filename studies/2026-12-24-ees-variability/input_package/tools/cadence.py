"""Survey-design diagnostic only. No measured flux enters this calculation.
For a sinusoid in flux, determine the *fraction of full flux range*
covered by sampling at reported visit mean position times. Noise-free.
"""
from collections import Counter,defaultdict
from datetime import datetime
from pathlib import Path
import csv,json,argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def table(f):
    with open(ROOT/'data'/f) as fp:return list(csv.DictReader(fp))
def main(out):
    out.mkdir(exist_ok=True,parents=True)
    pos=table('positions.csv')
    objects=table('targets.csv');plan=table('plan.csv')
    records=defaultdict(lambda:defaultdict(list))
    for r in pos:
        records[r['target']][r['visit']].append(datetime.fromisoformat(r['utc'].replace('Z','+00:00')).timestamp())
    lagbins=[(0,2),(2,3),(3,5),(5,9),(9,13),(13,18)]
    details=[];pair=[];gaps=[];names=[]
    with open(out/'visits.csv','w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(['target','batch','visit','mean_astrometric_time_h_from_first','n_positions'])
        for obj in objects:
            name=obj['target'];g=records[name]
            a=sorted((np.mean(v),k) for k,v in g.items())
            t=np.array([(z-a[0][0])/3600 for z,k in a])
            names.append(name);details.append(t)
            for (z,k),h in zip(a,t):
                w.writerow([name,obj['batch'],k,round(h,7),len(g[k])])
            diff=t[:,None]-t[None,:];gaps.extend(np.diff(t))
            pair.append([int(((diff>l)&(diff<=u)).sum()) for l,u in lagbins])
    pairs=np.array(pair);arr=np.array(gaps)
    res={'n':len(records),'positions':len(pos),'target_visits':sum(map(len,details)),'visits_hist':dict(sorted(Counter(map(len,details)).items())),
        'adjacent':len(arr),'gap_3_to_4p5':int(((arr>3)&(arr<=4.5)).sum()),
        'median_arc_h':round(float(np.median([float(z['arc_h']) for z in objects])),5),
        'lags_right_closed':[{'lo_h':l,'hi_h':u,'objects':int(np.sum(pairs[:,j]>0)),'pairs':int(pairs[:,j].sum())} for j,(l,u) in enumerate(lagbins)],
        'plan':{b:dict(total=sum(r['batch']==b for r in plan),est_interior=sum(r['batch']==b and float(r['approx_edge_px'])>5 for r in plan)) for b in ['A','B']}}
    assert res['n']==532 and res['positions']==7380 and res['target_visits']==2851
    # Fixed light-curve phase grid, same number of trials per target.
    # P is a photometric repeat time, not necessarily a rotation period.
    t=np.full((len(details),max(map(len,details))),np.nan)
    for i,ts in enumerate(details):t[i,:len(ts)]=ts
    ph=2*np.pi*np.arange(128)/128
    grid=sorted(set([round(e,2) for e in np.arange(2,24.01,.25)]+[3.74,7.48,1.87]))
    with open(out/'window.csv','w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow('photometric_period_h q10_range_fraction median_range_fraction q90_range_fraction fraction_below_half'.split())
        for p in grid:
            vals=np.sin(2*np.pi*t[:,:,None]/p+ph)
            frac=(np.nanmax(vals,axis=1)-np.nanmin(vals,axis=1))/2
            w.writerow([p]+[round(float(v),6) for v in [*np.quantile(frac,[.1,.5,.9]),np.mean(frac<.5)]])
    print(json.dumps(res,ensure_ascii=False,indent=2))
    (out/'cadence.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=Path('run/design'));main(p.parse_args().out)
