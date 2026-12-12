import json, os, hashlib, subprocess, concurrent.futures
from pathlib import Path
from urllib.parse import urlencode
cfg=json.load(open('config/settings.json'))
root=Path(os.getenv('WORK','/tmp/check04'))
root.mkdir(exist_ok=True)
base=Path('../../archive/euclid-ees/subaru/des/results')
def read(p):return json.loads(p.read_text())
ids=[r['product'] for r in read(base/'cfht/download-2003-2017.json') if r['utc'].startswith('2004')]
rows=[r for r in read(base/'cfht-exact-exposures.json') if r['productID'] in ids]
prev=Path('../2026-12-12-p1574-cfht2010-validation')
urls={'de440s.bsp':'https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp'}
for r in rows:
    ra,dec=r['ra_deg'],r['dec_deg']
    p=r['productID']
    urls[p+'.fits']='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?'+urlencode(dict(ID='cadc:CFHT/'+p+'.fits.fz',CIRCLE=f'{ra} {dec} {cfg["radius"]/3600}'))
    night=r['utc'][:10]
    q=f"SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.10))"
    urls[night+'.csv']='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    urls[night+'.fits']='https://www.legacysurvey.org/viewer/fits-cutout?'+urlencode(dict(ra=ra,dec=dec,layer='ls-dr10',bands='r',pixscale=.262,size=1300))
def fetch(item):
    name,url=item
    path=root/name
    if not path.exists():
        subprocess.run(['curl','-fsSL','--retry','2','--max-time','100',url,'-o',str(path)],check=True)
    data=path.read_bytes()
    print(name,len(data),data[:45],flush=True)
    return [name,url,len(data),hashlib.sha256(data).hexdigest()]
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        Path('results/manifest.json').write_text(json.dumps(list(pool.map(fetch,urls.items())),indent=2))
