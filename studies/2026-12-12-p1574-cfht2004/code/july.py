from get import *
import sys
from astropy.time import Time
from astropy.io import fits
from astropy.utils import iers
iers.conf.auto_download=False
sys.path.insert(0,str(root/'dynamics/subaru/validation/code'))
from frozen import project
july=read(Path('config/july.json'))
ids=july['ids']
rows=[r for r in read(base/'cfht-exact-exposures.json') if r['productID'] in ids]
data={}
times=[]
for r in rows:
    p=r['productID']
    b=r['energy_bandpassName'][0]
    ra,dec=r['ra_deg'],r['dec_deg']
    data[p+'.fits']='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?'+urlencode(dict(ID='cadc:CFHT/'+p+'.fits.fz',CIRCLE=f'{ra} {dec} {cfg["radius"]/3600}'))
    data[b+'.fits']='https://www.legacysurvey.org/viewer/fits-cutout?'+urlencode(dict(ra=ra,dec=dec,layer='ls-dr10',bands=b,pixscale=.262,size=1300))
Path('results/july-manifest.json').write_text(json.dumps([fetch(u) for u in data.items()],indent=1)+'\n')
for r in rows:
    h=fits.getheader(root/(r['productID']+'.fits'))
    t=Time(h['DATE-OBS']+'T'+h['UTC-OBS'])+h['EXPTIME']/172800
    print(t.isot,(t-Time(r['utc'])).sec)
    assert abs((t-Time(r['utc'])).sec)<2
    times.append(t.mjd)
pred=project(read(root/'dynamics/fits/0.12/refit_state_source.json'),root/'de440s.bsp',Time(times,format='mjd'),'cfht',False)[0]
