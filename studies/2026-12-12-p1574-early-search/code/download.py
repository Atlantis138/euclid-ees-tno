from common import *
from urllib.parse import urlencode
import concurrent.futures,requests,time
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
def fetch(item):
    name,url=item
    file=root/name
    if not file.exists():
        try:
            with requests.Session() as client:
                client.mount('https://',HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
                r=client.get(url,timeout=(12,90))
                r.raise_for_status()
                assert r.content.startswith(b'SIMPLE' if name.endswith('fits') else b'source_id'),r.content[:70]
                file.write_bytes(r.content)
        except Exception as e:
            print(name,str(e)[:120],flush=True)
            return [name,url,str(e)[:160]]
    print(name,file.stat().st_size,flush=True)
    return [name,url,file.stat().st_size,digest(file)]
def go(kind,rows):
    urls={}
    for row in rows:
        p=row['id'];b=row['band'][0];ra,dec=row['C']['xy']
        n=row['utc'][:10]
        if kind=='cfht':
            urls[p+'.fits']='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?'+urlencode(dict(ID='cadc:CFHT/'+p+'.fits.fz',CIRCLE=f'{ra} {dec} {180/3600}'))
        else:
            urls[p+'.fits']='https://astroarchive.noirlab.edu/api/retrieve/'+row['md5']+'/?hdus=0,'+str(row['chip']['hdu'])
        q=f"SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.14))"
        urls[n+'.csv']='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
        urls[n+b+'.fits']='https://www.legacysurvey.org/viewer/fits-cutout?'+urlencode(dict(ra=ra,dec=dec,layer='ls-dr10',bands=b,pixscale=.262,size=1700))
    with concurrent.futures.ThreadPoolExecutor(5) as pool:save(res/(kind+'-files.json'),list(pool.map(fetch,urls.items())))
if __name__=='__main__':go(sys.argv[1],read(Path('config/'+sys.argv[1]+'.json')))
