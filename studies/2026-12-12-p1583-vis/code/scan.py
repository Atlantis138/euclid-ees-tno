import json,numpy as np, os,hashlib,requests,sys,time
from pathlib import Path
from matplotlib.path import Path as Poly
from concurrent.futures import ThreadPoolExecutor
A=Path('../../archive/euclid-ees/data')
W=Path(os.getenv('WORK','/tmp/p583'));W.mkdir(exist_ok=True,parents=True)
cfg=json.load(open('config/search.json'))
obs=json.load(open(A/'inventory.json'))['obs']
p=np.array([[2460309.289703958,12.816615300337203,5.74035746939082],[2460309.8090798855,12.817433647121037,5.741531207885812]])
rows={}
for o in obs:
 for f in o['vis']:
  jd=f['mjd']+2400000.5+(f['exp']/2+9.3)/86400
  pos=p[0,1:]+(jd-p[0,0])*np.diff(p[:,1:],axis=0)[0]/np.diff(p[:,0])[0]
  if np.linalg.norm((pos-[f['ra'],f['dec']])*[.995,1])>cfg['radius_deg']:continue
  k=o['id']+'_'+f['seq']+('L' if f['exp']>300 else 'S')
  rows[k]=dict(jd=jd,pos=pos.tolist(),exp=f['exp'],inside=bool(Poly(f['poly']).contains_point(pos)),url='https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/VIS_QUAD/'+o['id']+'/'+f['file'])
if __name__=='__main__':json.dump(rows,open('results/coverage.json','w'),indent=1);print(len(rows),[k for k,r in rows.items() if r['inside']])
