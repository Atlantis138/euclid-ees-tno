from scan import *
import csv,sep
from astropy.coordinates import get_sun
from astropy.time import Time
import matplotlib.pyplot as plt
R=list(csv.DictReader(open('results/vis.csv')))
sun=get_sun(Time(p[0,0]+.3,format='jd'))
a,d=np.radians(p[0,1:])
s=sun.cartesian.xyz.value;s/=np.linalg.norm(s)
v=-np.array([[-np.sin(a),np.cos(a),0],[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]])@s
C=5.99e-6*np.linalg.norm(v)/149597870.7*206264.8*3600**2
v/=np.linalg.norm(v)
def good(r):
 return int(r['bad'])==0 and float(r['forced'])>=5
def strict(r):
 return good(r) and float(r['margin'])>25 and int(r['flag'])==0
def fit(label,L,floor=10):
 k=[r['ID'] for r in L];g=np.array([j[:5] for j in k])
 t=np.array([(rows[j]['jd']-p[0,0])*24 for j in k])
 z=(np.array([[float(r['ra']),float(r['dec'])] for r in L])-p[0,1:])*[3600*np.cos(d),3600]
 u=z@np.array([v,[-v[1],v[0]]]).T
 V=np.diag([(187/float(r['snr']))**2+64 for r in L])+floor**2*(g[:,None]==g)
 B=np.linalg.inv(V)*1e6
 chi=0
 for j in range(2):
  M=np.array([np.ones_like(t),t,t*t/2][:3-j]).T
  cov=np.linalg.inv(M.T@B@M);b=cov@M.T@B@u[:,j]
  res=u[:,j]-M@b;chi+=res@B@res
  if not j:
   acc=b[-1];err=np.sqrt(cov[-1,-1])
   if label=='strict':
    xx=np.linspace(-1,16,100)
    plt.figure(figsize=(7,3.5))
    plt.errorbar(t,1000*(res+acc*(t-7)**2/2),np.sqrt(V.diagonal()),fmt='o',capsize=3)
    plt.plot(xx,500*acc*(xx-7)**2);plt.xlabel('Hours since JD 2460309.289704 UTC');plt.ylabel('Anti-solar residual (mas)')
    plt.tight_layout();plt.savefig('results/curve.png',dpi=160)
 print(label,len(L),round(chi,2),2*len(L)-5,*np.round([acc,err,acc/err,C/acc,C/(acc+err),C/(acc-err),(acc-C/34.433)/err],6))
L=list(filter(strict,R))
print('sample N chi2 dof k sigma significance AU low high tension')
fit('strict',L);fit('floor20',L,20);fit('relaxed',list(filter(good,R)))
for label,sub in [('short',[r for r in L if r['ID'].endswith('S')]),('original',[r for r in L if r['ID'][:5] in cfg['baseline']])]+[(k,[r for r in L if not r['ID'].startswith(k)]) for k in sorted(set(r['ID'][:5] for r in L))]:
 fit(label,sub)
rng=np.random.default_rng(583)
fig,axs=plt.subplots(4,5,figsize=(11,9))
with open('results/blanks.csv','w') as file:
 w=csv.writer(file);w.writerow(['key','N','blank5','recovered','median_offset_pix'])
 for ax in axs.flat:ax.axis('off')
 for ax,r in zip(axs.flat,L):
  k=r['ID'];z=np.load(W/(k+'.npz'));x,y=map(lambda j:round(float(z[j])),['x','y'])
  im,er,f=z['ar'];bad=(f.astype(int)&~(1<<24)!=0)|(er<=0)|~np.isfinite(im+er)
  def box(i,j):return np.s_[j-8:j+9,i-8:i+9]
  a=box(x,y);sn=(im[a]-np.nanmedian(im[a]))/er[a]
  ax.imshow(np.where(bad[a],np.nan,sn),origin='lower',cmap='gray',vmin=-2,vmax=6)
  ax.plot([8],[8],marker='o',ms=28,mfc='none',mec='orange');ax.set_title(k)
  n=hits=rec=0;off=[]
  Y,X=np.indices((17,17))
  for i,j in zip(rng.integers(max(9,x-400),min(2039,x+400),300),rng.integers(9,len(im)-9,300)):
   a=box(i,j)
   if np.hypot(i-x,j-y)<18 or bad[a][5:12,5:12].any():continue
   b=im[a]-np.nanmedian(im[a][~bad[a]]);e=er[a].copy()
   def snr(b):
    F,E,_=sep.sum_circle(b,[8.],[8.],3,err=e)
    return F[0]/E[0],E[0]
   q,h=snr(b);n+=1;hits+=int(q>=5)
   cx,cy=rng.uniform(7.5,8.5,2);ps=np.exp(-((X-cx)**2+(Y-cy)**2)/(2*.85**2))
   b=b+ps/ps.sum()*10*h
   xx,yy,_=sep.winpos(b,[8.],[8.],.8)
   dist=np.hypot(xx[0]-cx,yy[0]-cy);off.append(dist)
   rec+=int(snr(b)[0]>=5 and dist<=5)
  w.writerow([k,n,hits,rec,np.nanmedian(off)])
fig.tight_layout();fig.savefig('results/stamps.png',dpi=120)
