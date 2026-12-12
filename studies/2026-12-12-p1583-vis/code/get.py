from scan import *
import warnings
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings('ignore')
def read(k,h,a=0,b=8640):
 path=W/f'{k}.{h}.{a}.{b}'
 if not path.exists():
  s=17280+h*(8640+((2048*2066*4+2879)//2880)*2880)+a
  for j in range(4):
   try:
    r=requests.get(rows[k]['url'],headers={'Range':f'bytes={s}-{s+b-1}'},timeout=25)
    assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {s}-') and len(r.content)==b,r.status_code
    path.write_bytes(r.content);break
   except Exception as e:
    if j==3:raise
    time.sleep(2**j)
 return path.read_bytes()
def head(t):
 k,i=t
 h=fits.Header.fromstring(read(k,3*i).decode())
 assert h['EXTNAME'].endswith('.SCI')
 return np.array([h['CRVAL1'],h['CRVAL2']])
pool=ThreadPoolExecutor(16)
if __name__=='__main__':
 print(list(pool.map(head,[('66335_0L',i) for i in range(144)]))[:3])
