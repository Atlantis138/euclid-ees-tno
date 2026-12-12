import csv,json,os,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from astropy.time import Time
from astropy.utils import iers
from astropy.coordinates import solar_system_ephemeris,EarthLocation
iers.conf.auto_download=False
sys.path.insert(0,str(Path('../2026-12-11-p1574-refit-2019/code').resolve()))
import refit2019 as rf
root=Path(os.getenv('WORK','/tmp/early574'))
root.mkdir(exist_ok=True)
kernel=Path(os.getenv('KERNEL','/tmp/check04/de440s.bsp'))
arg=SimpleNamespace(work=root/'engine',kernel=kernel)
if not (arg.work/'subaru').exists():rf.cmd_setup(arg)
sub=arg.work/'subaru'
sys.path.insert(0,str(sub/'validation/code'))
from frozen import *
from orbit import GM
from link import RV_SCALE
assert digest(kernel)==KERNEL_SHA
SITES['subaru2019']=SUBARU
SITES['eso']=EarthLocation.from_geodetic(-70.404,-24.627,2635)
SITES['lasilla']=EarthLocation.from_geodetic(-70.735,-29.258,2400)
base=Path('../../archive/euclid-ees/subaru/des/results')
res=Path('results')
def read(p):return json.loads(p.read_text())
def save(p,x):p.write_text(json.dumps(x,indent=1,allow_nan=False)+'\n')
cfg=read(Path('config/search.json'))
