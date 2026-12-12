from pathlib import Path
import json, subprocess, hashlib, concurrent.futures
from urllib.parse import urlencode
base=Path('../../archive/euclid-ees/subaru/des/results/cfht/large-2010')
rows=json.loads((base/'cfht-2010-large-crops.json').read_text())
def fetch(r):
    p=r['productID']
    url='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?'+urlencode(dict(ID='cadc:CFHT/'+p+'.fits.fz',CIRCLE=f"{r['ra_deg']} {r['dec_deg']} {140/3600}"))
    path=Path('/tmp/'+p+'.fits')
    subprocess.run(['curl','-fsSL','--retry','3','--max-time','60',url,'-o',str(path)],check=True)
    return [p,url,path.stat().st_size,hashlib.sha256(path.read_bytes()).hexdigest()]
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        Path('manifest.json').write_text(json.dumps(list(pool.map(fetch,rows)),indent=2))
