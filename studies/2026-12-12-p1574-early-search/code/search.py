from common import *
from scipy.interpolate import CubicSpline
import requests,io,time,concurrent.futures
from archive import CADC,CADC_FIELDS,NOIR
import hashlib
tab=np.load(root/'C.npz')
curve=CubicSpline(tab['mjd'],np.c_[np.unwrap(tab['xy'][:,0],period=360),tab['xy'][:,1]])
def query(key):
    kind,year=key.split('-');year=int(year)
    lo,hi=Time([f'{year}-01-01',f'{year+1}-01-01']).mjd
    if kind=='cadc':
        clauses=[]
        for m in np.arange(lo,hi,61):
            n=min(m+61,hi)
            xy=curve(np.linspace(m,n,80))
            a,b=xy.min(0)-.06;c,d=xy.max(0)+.06
            a%=360;c%=360
            clauses.append(f"(p.time_bounds_lower BETWEEN {m} AND {n} AND INTERSECTS(POLYGON('ICRS',{a:.5f},{b:.5f},{c:.5f},{b:.5f},{c:.5f},{d:.5f},{a:.5f},{d:.5f}),p.position_bounds)=1)")
        q=f"SELECT o.collection,{CADC_FIELDS} FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID WHERE o.collection IN ('CFHT','SUBARU') AND p.time_exposure>=20 AND ({' OR '.join(clauses)})"
        return CADC,q
    xy=curve(np.arange(lo,hi))
    mid=xy.mean(0);radius=np.linalg.norm(xy-mid,axis=1).max()
    if kind=='box':
        a,b=xy.min(0)-1.3;c,d=xy.max(0)+1.3
        op='OR' if a%360>c%360 else 'AND'
        q=f"SELECT TOP 30000 dp_id,instrument,ra,dec,mjd_obs,exposure,filter_path FROM dbo.raw WHERE mjd_obs BETWEEN {lo} AND {hi} AND dp_cat='SCIENCE' AND dp_tech LIKE 'IMAGE%' AND exposure>=20 AND dec BETWEEN {b:.5f} AND {d:.5f} AND (ra>={a%360:.5f} {op} ra<={c%360:.5f})"
        return 'https://archive.eso.org/tap_obs/sync',q
    if kind=='eso':
        q=f"SELECT TOP 30000 dp_id,instrument,ra,dec,mjd_obs,exposure,filter_path FROM dbo.raw WHERE mjd_obs BETWEEN {lo} AND {hi} AND dp_cat='SCIENCE' AND dp_tech LIKE 'IMAGE%' AND exposure>=20 AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{mid[0]%360:.5f},{mid[1]:.5f},{radius+1.3:.4f}))"
        return 'https://archive.eso.org/tap_obs/sync',q
    a,b=xy.min(0)-1.3;c,d=xy.max(0)+1.3
    field=['archive_filename','md5sum','dateobs_center','caldat','ra_center','dec_center','proposal','exposure','ifilter','prod_type','proc_type','release_date','instrument']
    bounds=[a%360,c%360]
    if bounds[0]>bounds[1]:bounds=[bounds[0],360] if kind=='west' else [0,bounds[1]]
    return NOIR,dict(outfields=field,search=[['caldat',f'{year}-01-01',f'{year}-12-31'],['ra_center',*bounds],['dec_center',b,d],['obs_type','object'],['prod_type','image'],['exposure',20,9999]])
def run(key):
    file=root/(key+'.json')
    if file.exists():return
    url,q=query(key)
    log=dict(key=key,url=url,query=q,failures=[])
    for attempt in range(3):
        try:
            if type(q)==str:
                r=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=(10,65))
                r.raise_for_status()
                assert 'observationid' in r.text[:250].lower() or 'dp_id' in r.text[:150].lower(),r.text[:120]
                rows=list(csv.DictReader(io.StringIO(r.text)))
            else:
                r=requests.post(url,params={'limit':0},json=q,timeout=(10,80))
                r.raise_for_status()
                rows=r.json()[1:]
            log.update(count=len(rows),bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest())
            save(file,dict(log,rows=rows))
            print(key,len(rows),flush=True);break
        except Exception as e:
            log['failures'].append(str(e)[:160])
            if attempt==0:print(key,str(e)[:160],flush=True)
            time.sleep(2**attempt)
    save(root/(key+'.log'),log)
if __name__=='__main__':
    jobs=[]
    for y in range(2015,1998,-1):
        jobs.extend([k+'-'+str(y) for k in ['cadc','eso','west']])
        if query('west-'+str(y))[1]!=query('east-'+str(y))[1]:jobs.append('east-'+str(y))
    if '--box' in sys.argv:jobs=['box-'+str(y) for y in range(1999,2016)]
    with concurrent.futures.ThreadPoolExecutor(6) as pool:list(pool.map(run,jobs))
    save(res/('boxes.json' if '--box' in sys.argv else 'queries.json'),[read(root/(key+'.log')) for key in jobs])
