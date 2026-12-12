from search import *
from decam import header,find_ccd
(root/'headers').mkdir(exist_ok=True)
records={}
for path in sorted(root.glob('*-20*.json')):
    if path.name.split('-')[0] not in ('east','west'):continue
    for r in read(path)['rows']:
        if r['instrument']!='decam' or r['proc_type']!='instcal' or not r['ifilter'] or r['ifilter'].split()[0] not in list('griz') or float(r['exposure'])<30:continue
        m=Time(r['dateobs_center']).mjd
        x,y=curve(m)
        if np.hypot((r['ra_center']-x+180)%360-180,r['dec_center']-y)>1.18:continue
        records.setdefault((r['dateobs_center'][:19],r['ifilter'][0]),[]).append(r)
def task(pair):
    key,rs=pair
    errors=[]
    for r in sorted(rs,key=lambda r:('v1.' not in r['archive_filename'],r['archive_filename'])):
        try:
            h=header(r['md5sum'],root)
            m=Time(h[0]['DATE-OBS']).mjd+float(h[0]['EXPTIME'])/172800
            x,y=curve(m)
            chips=find_ccd(h,dict(ra_deg=x%360,dec_deg=y,operational_major_arcsec=8,alternate_radec_deg={'self':[x%360,y]}))
            print(key,r['exposure'],[(c['ccd'],round(c['edge_distance_arcsec'])) for c in chips],flush=True)
            return dict(id=Path(r['archive_filename']).name,md5=r['md5sum'],mjd=m,band=key[1],exp=r['exposure'],chips=chips,errors=errors)
        except Exception as e:errors.append(str(e)[:100])
    print(key,errors[:1],flush=True)
    return dict(id=key,errors=errors)
with concurrent.futures.ThreadPoolExecutor(5) as pool:save(res/'chips.json',list(pool.map(task,sorted(records.items()))))
