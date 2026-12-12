from get import *
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
import sys, numpy as np
from types import SimpleNamespace
sys.path.insert(0,str(Path('../2026-12-11-p1574-refit-2019/code').resolve()))
import refit2019 as rf
args=SimpleNamespace(work=root/'dynamics',kernel=root/'de440s.bsp')
assert hashlib.sha256(args.kernel.read_bytes()).hexdigest()==rf.CFG['kernel_sha256']
if not (args.work/'subaru').exists():rf.cmd_setup(args)
sys.path.insert(0,str(args.work/'subaru/validation/code'))
from frozen import project
def timing(file,r):
    h=fits.getheader(file)
    stamp=h['DATE-OBS']+'T'+h['UTC-OBS'].split(':')[0].zfill(2)+':'+h['UTC-OBS'].split(':',1)[1]
    start=Time(stamp,scale='utc')
    mid=start+float(h['EXPTIME'])/2/86400
    dt=(mid-Time(r['utc'])).sec
    dm=(start-Time(h['MJD-OBS'],format='mjd')).sec
    print(file.name,stamp,mid.isot,dt,dm)
    assert abs(dt)<2 and abs(dm)<2
    return mid.mjd
series=read(base/'cfht/large-2010/cfht-2010-large-crops.json')
times=[timing(root.parent/'cfhtcheck'/(r['productID']+'.fits'),r) for r in series]
t=Time(np.mean(times[:4]),format='mjd')
ts=Time([timing(root/(r['productID']+'.fits'),r) for r in rows],format='mjd')
log=(prev/'results/log.txt').read_text().splitlines()
loo=np.array([float(l.split('shift ')[1].split()[1]) for l in log if 'Gaia stars' in l][:4])
sig=np.array([float(l.split('scatter ')[1].split()[1]) for l in log if 'sigma_pix' in l][:4])
cent=[l.split('arcsec ')[1] for l in log if 'centroid, residual' in l]
sn=np.array([float(l.split()[2]) for l in cent])
xy=np.array([np.fromstring(l.split('[')[1].split(']')[0],sep=' ') for l in cent])
random=np.sqrt(np.sum(loo**2+(sig*.187/sn)**2))/4
old=read(base/'joint/refit.json')
state=read(base/'joint/refit_state_source.json')
p,cv,_=project(state,args.kernel,Time(times[:4]+[t.mjd],format='mjd'),'cfht',False)
normal=p[-1]+(xy-p[:4]).mean(0)
print('2010 normal',t.isot,normal,'random',random,'O-C arcsec',(normal-p[-1])*3600,'cov',cv[-1])
saved={}
for floor in [None,cfg['night_floor']]+cfg['sensitivity']:
    fit=old
    snap=state
    if floor:
        row=dict(site='cfht',utc=t.isot,ra_deg=normal[0],dec_deg=normal[1],sigma_arcsec=np.hypot(floor,random),source='Gaia 2010 mean')
        fit=rf.run_refit(args,rf.archived_added(args)+[row],str(floor))
        snap=read(args.work/'fits'/str(floor)/'refit_state_source.json')
    pred,cov,_=project(snap,args.kernel,ts,'cfht',False)
    print('fit',floor,rf.summarize(fit),'delta',fit['chi2']-old['chi2'])
    if not floor:adopt=pred
    arc=np.c_[np.cos(np.deg2rad(pred[:,1])),np.ones(len(pred))]*3600
    print('shifts',((pred-adopt)*arc).round(3),'major sigmas',np.sqrt(np.linalg.eigvalsh(cov)[:,1]))
    for a in read(base/'cfht/fit-2004/added.json'):
        if a['source'] in ids:
            i=ids.index(a['source'])
            print(a['source'],'old minus pred',([a['ra_deg'],a['dec_deg']]-pred[i])*arc[i])
    saved[str(floor)]=dict(rf.summarize(fit),positions=pred.tolist(),covariance=cov.tolist(),times=ts.isot.tolist())
    Path('results/orbits.json').write_text(json.dumps(saved,indent=1)+'\n')
