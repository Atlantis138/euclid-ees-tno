from common import *
fits=read(res/'fits.json')
data=list(csv.DictReader(open(res/'candidates.csv')))
cf=[r for r in data if r['instrument']=='MegaPrime' and r['product']=='2' and (r['utc'][:4] in ('2003','2006','2014') or r['id'] in ['1257742p','1257743p','1257745p'])]
def plan(data,site):
    t=Time([float(r['mjd']) for r in data],format='mjd')
    for label,fit in fits.items():
        xy,cv,_=project(fit,kernel,t,site,False)
        for r,q,c in zip(data,xy,cv):
            r[label]=dict(xy=q.tolist(),cov=c.tolist())
    return data
if __name__=='__main__':
    save(Path('config/cfht.json'),plan(cf,'cfht'))
    ep=read(Path('../2026-12-12-p1574-cfht2004/results/orbits.json'))['0.12']
    t=Time(ep['times'])
    loc=np.array(ep['positions'])
    factor=np.c_[np.cos(np.deg2rad(loc[:,1])),np.ones(len(t))]*3600
    for key,fit in fits.items():
        p,c,_=project(fit,kernel,t,'cfht',False)
        shifts=(p-loc)*factor
        print(key,'relative to earlier offset site',shifts[[0,2,5]]+[.65063331,.38770474],'sigma',np.sqrt(np.linalg.eigvalsh(c[[0,2,5]])))
