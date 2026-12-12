from common import *
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.ticker import MaxNLocator
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.8),gridspec_kw={'width_ratios':[1.4,1]},layout='constrained')
old=read(Path('../2026-12-12-p1574-cfht2004/results/orbits.json'))['0.12']['positions'][2]
for label,s,color in zip('ABCD',['Adopted','+ 2019','+ 2010','+ 2017'],['#64748b','#be6b09','#00699b','#00835d']):
    d=np.load(root/(label+'.npz'))
    a.plot(Time(d['mjd'],format='mjd').jyear,np.sqrt(np.linalg.eigvalsh(d['cov'])[:,1]),lw=1.8,color=color,label=label+'   '+s)
    f=read(res/'predictions04.json')[label]
    dx=(np.array(f['positions'][2])-old)*[np.cos(np.deg2rad(old[1])),1]*3600+[.65063331,.38770474]
    e,v=np.linalg.eigh(f['covariance'][2])
    b.add_patch(Ellipse(dx,2*np.sqrt(e[1]),2*np.sqrt(e[0]),angle=np.degrees(np.arctan2(v[1,1],v[0,1])),fc='none',ec=color,lw=1.5))
    b.scatter(*dx,color=color,s=27)
    b.annotate(label,dx,xytext={'A':(4,7),'B':(4,6),'C':(10,-5),'D':(-10,-12)}[label],textcoords='offset points',color=color,weight='bold')
a.set(xlim=(1999,2016),ylim=(0,None),xlabel='Year',ylabel='Major axis, 1σ (arcsec)',title='Conditional orbit uncertainty at CFHT')
a.legend(frameon=False);a.xaxis.set_major_locator(MaxNLocator(integer=True))
b.scatter(0,0,marker='x',s=60,color='black')
b.set(xlim=(-1,1),ylim=(-.75,1.25),aspect='equal',xlabel='East (arcsec)',ylabel='North (arcsec)',title='2004 Sep 12   /   761436p')
b.text(-.94,-.69,'×   Earlier post-hoc position',fontsize=9)
for ax in [a,b]:
    ax.grid(alpha=.18)
    ax.spines[['right','top']].set_visible(False)
fig.savefig(res/'comparison.png',dpi=160)
