from common import *
old=Path('../2026-12-12-p1574-cfht2004')
t=Time(read(old/'results/orbits.json')['0.12']['times'])
# Same pre-existing Gaia/SEP fixed-position extraction. Do not run A1.
sys.path.insert(0,str(old.resolve()/'code'))
here=Path.cwd();os.chdir(old)
import get
os.chdir(here)
get.root=kernel.parent
states={}
for l,s in read(res/'fits.json').items():
    p,c,_=project(s,kernel,t,'cfht',False)
    states[l]=dict(positions=p.tolist(),covariance=c.tolist())
save(res/'predictions04.json',states)
src=(old/'code/pixels.py').read_text()
src=src.replace("results/orbits.json","results/predictions04.json").replace("orbits['None']","orbits['A']").replace("['None','0.12']","['A','C']").replace("label!='None'","label!='A'").replace("label=='0.12'","label=='C'").replace('With 2010','C solution')
exec(src.split('# A1.')[0])
