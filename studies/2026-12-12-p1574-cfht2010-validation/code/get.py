import json, os, hashlib, subprocess, concurrent.futures
from pathlib import Path
from urllib.parse import urlencode
cfg=json.load(open('config/test.json'))
root=Path(os.getenv('WORK','/tmp'))/'cfhtcheck'
root.mkdir(exist_ok=True)
ra,dec=cfg['center']
q="SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',357.69216,-0.67046,0.08333333))"
urls={'gaia.csv':'https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))}
for b in cfg['bands']:
    urls[b+'.fits']='https://www.legacysurvey.org/viewer/fits-cutout?'+urlencode(dict(ra=ra,dec=dec,layer='ls-dr10',bands=b,pixscale=.262,size=1000))
for p,url,_,_ in json.load(open('../2026-12-12-p1574-cfht2010/manifest.json')):
    urls[p+'.fits']=url
def fetch(item):
    name,url=item
    path=root/name
    if not path.exists():
        subprocess.run(['curl','-fsSL','--retry','2','--max-time','100',url,'-o',str(path)],check=True)
    data=path.read_bytes()
    print(name,len(data),data[:45],flush=True)
    return [name,url,len(data),hashlib.sha256(data).hexdigest()]
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        Path('results/manifest.json').write_text(json.dumps(list(pool.map(fetch,urls.items())),indent=2))
