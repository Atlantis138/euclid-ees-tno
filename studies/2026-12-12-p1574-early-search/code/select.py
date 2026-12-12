from search import *
from archive import polygon_distance
from collections import Counter
matches=[]
def add(site,p,m,ra,dec,band,exp,dist,inst,typ):
    x,y=curve(m)
    d=np.hypot(((ra-x+180)%360-180)*np.cos(np.deg2rad(y)),dec-y) if dist is None else dist/3600
    if d<({'noir':1.21,'eso':.93}.get(site,.025)):
        matches.append(dict(site=site,id=p,utc=Time(m,format='mjd').isot,mjd=m,instrument=inst,product=typ,band=band,exp=exp,distance_deg=round(d,6),ra=x%360,dec=y))
for path in sorted(root.glob('*-2*.json'))+sorted(root.glob('*-1999.json')):
    site=path.name.split('-')[0]
    for r in read(path)['rows']:
        if site=='cadc':
            m=(float(r['time_bounds_lower'])+float(r['time_bounds_upper']))/2
            x,y=curve(m)
            poly=r['position_bounds'].split()
            if poly[0].lower()!='polygon':print('no polygon',r['productID']);continue
            z=np.array(poly[1:],float).reshape(-1,2)
            z[:,0]=(z[:,0]-x+180)%360-180
            dist=polygon_distance('polygon '+' '.join(map(str,z.flatten())),0,y)
            add(r['collection'],r['productID'],m,x,y,r['energy_bandpassName'],float(r['time_exposure']),dist,r['instrument_name'],r['calibrationLevel'])
        elif site in ('eso','box'):
            if site=='eso' and (root/path.name.replace('eso','box')).exists():continue
            add('eso',r['dp_id'],float(r['mjd_obs'])+float(r['exposure'])/172800,float(r['ra']),float(r['dec']),r['filter_path'],r['exposure'],None,r['instrument'],'raw')
        else:
            if not r.get('dateobs_center'):continue
            add('noir',Path(r['archive_filename']).name,Time(r['dateobs_center']).mjd,r['ra_center'],r['dec_center'],r['ifilter'].split()[0] if r['ifilter'] else '-',r['exposure'],None,r['instrument'],r['proc_type'])
matches.sort(key=lambda x:x['mjd'])
with open(res/'candidates.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=matches[0],lineterminator='\n')
    w.writeheader();w.writerows(matches)
print(Counter((r['instrument'],r['product']) for r in matches))
for r in matches:
    if r['product'] in ['1','raw'] and r['instrument'] in ['MegaPrime','decam']:continue
    print(r['utc'][:16],r['instrument'],r['id'][:24],r['band'][:10],round(float(r['exp'])),r['distance_deg'])
