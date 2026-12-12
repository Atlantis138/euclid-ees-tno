from get import *
from astropy.time import Time
import numpy as np,sep
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib.pyplot as plt
orbits=read(Path('results/orbits.json'))
pred=np.array(orbits['None']['positions'])
import sys
extra='--july' in sys.argv
if extra:
    from july import rows,ids,pred,july
legacy=np.load(base/'cfht/analysis-2004/reference.npy')
px=cfg['pix']
med=np.median
def mad(a):return med(abs(a-med(a)))*1.4826
def sample(a,x):return map_coordinates(a,np.asarray(x).T[::-1],order=1)
def reduce(a):
    a=a.astype('f4')
    b=sep.Background(a)
    a-=b.back()
    s=sep.extract(a,5,err=b.globalrms)
    xy=np.c_[s['x'],s['y']]
    return a,s,xy,cKDTree(xy)
def stars(w,band,trans):
    col={'g':2,'r':3,'i':4,'z':5}[band]
    cat=legacy[(legacy[:,-1]==1)&(legacy[:,col]>3)&(legacy[:,col]<240)]
    c=trans(w.all_world2pix(cat[:,:2],0))
    d,j=tree.query(c)
    m=(d<2)&(c.min(axis=1)>18)&((np.array(a.shape[::-1])-c).min(axis=1)>18)
    j=j[m]
    sig=med(np.sqrt(s['a'][j]*s['b'][j]))
    f=gaussian_filter(a,sig)*4*np.pi*sig**2
    scale=sample(f,xy[j])/cat[m,col]
    print(band,'stars, sigma_pix, counts/nMgy, scatter',len(j),sig,med(scale),mad(scale))
    return sig,f,med(scale),xy[j],cat[m,col]
frames=[]
for k,r in enumerate(rows):
    p=r['productID']
    night=r['utc'][:10]
    g=np.genfromtxt(root/(night+'.csv'),delimiter=',',skip_header=1)
    g=g[np.isfinite(g[:,1:5]).all(1)]
    gaia=g[:,1:3]+(Time(r['utc']).jyear-2016)*g[:,3:5]/3.6e6/np.c_[np.cos(np.deg2rad(g[:,2])),np.ones(len(g))]
    for h in fits.open(root/(p+'.fits')):
        if h.data is None:continue
        w=WCS(h.header)
        t=w.all_world2pix(pred,0)[k]
        if np.all((t>0)&(t<h.data.shape[::-1])):break
    a,s,xy,tree=reduce(h.data)
    c=w.all_world2pix(gaia,0)
    d=(xy[:,None]-c).reshape(-1,2)*px
    bins,n=np.unique(np.round(d[np.linalg.norm(d,axis=1)<35]),axis=0,return_counts=True)
    v=bins[n.argmax()]/px
    for _ in range(3):
        dist,j=tree.query(c+v)
        m=dist*px<1.5
        v=med(xy[j[m]]-c[m],axis=0)
    X=np.c_[c-t,np.ones(len(c))]
    for radius in [1.,.6,None]:
        A=X[m]
        beta=np.linalg.lstsq(A,xy[j[m]]-c[m],rcond=None)[0]
        if radius:
            dist,j=tree.query(c+X@beta)
            m=dist*px<radius
    res=xy[j[m]]-c[m]-A@beta
    err=med(np.linalg.norm(res,axis=1)/(1-np.diag(A@np.linalg.pinv(A))))*px
    v=beta[-1]
    pos=t+v
    edge=min(*pos,*(a.shape[::-1]-pos-1))
    print(p,'Gaia stars, LOO, edge, shift',len(set(j[m])),err,edge,v)
    sig,f,scale,st,flux=stars(w,r['energy_bandpassName'][0],lambda x:x+(x-t)@beta[:2]+v)
    if len(set(j[m]))<6 or not err<=.2 or edge<4*sig+2:continue
    J=(w.all_world2pix(pred[k]+np.eye(2)/3600,0)-t)@(np.eye(2)+beta[:2])
    frames.append((k,a,pos,J,sig,f,scale,st,flux))
rng=np.random.default_rng(cfg['seed'])
N=cfg['blanks']
ang=rng.uniform(0,2*np.pi,N)
offset=np.c_[np.cos(ang),np.sin(ang)]*np.sqrt(rng.uniform(8**2,60**2,(N,1)))
offset=np.vstack(([0,0],offset))
if extra:
    z=[]
    for k,a,pos,J,sig,f,scale,st,flux in frames:
        b=rows[k]['energy_bandpassName'][0]
        cosine=np.cos(np.deg2rad(pred[k,1]))
        ds=(offset+july['offset'])/[cosine,1]
        coords=pos+ds@J
        assert len(st)>=3 and np.minimum(coords,np.array(f.shape[::-1])-1-coords).min()>4*sig+2
        noise=mad(f)
        vals=sample(f,coords)/noise
        z.append(vals)
        print(b,'S/N, flux, uncertainty, expected S/N',vals[0],vals[0]*noise/scale,noise/scale,10**(.4*(22.5-np.array(july['expected_r'])-july['colors'][b]))*scale/noise)
        h=fits.open(root/(b+'.fits'))[0]
        w=WCS(h.header)
        a,s,xy,tree=reduce(h.data)
        sg,F,sc,_,_=stars(w,b,lambda x:x)
        d=sample(F,w.all_world2pix(pred[k]+ds/3600,0))
        print(b,'deep S/N',d[0]/mad(d))
    if len(z)==2:
        joint=np.sum(z,axis=0)/np.sqrt(2)
        print('combined, rank',joint[0],(1+sum(joint[1:]>=joint[0]))/len(joint))
    sys.exit()
nights=np.array([rows[u[0]]['utc'][:10] for u in frames])
fig,axes=plt.subplots(3,len(frames),figsize=(12,6.5),layout='constrained')
def panel(ax,F,xy,J):
    g=np.mgrid[-20:21,-20:21].reshape(2,-1).T[:,::-1]*.12
    cut=sample(F,xy+g@J).reshape(41,41)
    ax.imshow(cut,origin='lower',extent=[-2.46,2.46,-2.46,2.46],cmap='gray',vmin=-3,vmax=5)
    ax.add_patch(plt.Circle((0,0),.75,color='orange',fill=False))
    ax.set_xticks([]);ax.set_yticks([])
for label,sol in orbits.items():
    print('floor',label)
    z=[]
    for col,(k,a,pos,J,sig,f,scale,st,flux) in enumerate(frames):
        q=np.array(sol['positions'][k])
        cosine=np.cos(np.deg2rad(q[1]))
        x=pos+(q-pred[k])*3600@J
        M=np.diag([1/cosine,1])@J
        coords=x+offset@M
        noise=mad(f)
        val=sample(f,coords)/noise
        val[np.minimum(coords,np.array(f.shape[::-1])-1-coords).min(1)<4*sig+2]=np.nan
        z.append(val)
        if label in ['None','0.12']:
            line=int(label!='None')
            panel(axes[line,col],f/noise,x,M)
            axes[0,col].set_title(ids[k])
        if label=='0.12':
            h=fits.open(root/(rows[k]['utc'][:10]+'.fits'))[0]
            w=WCS(h.header)
            a,s,xy,tree=reduce(h.data)
            sg,F,sc,_,_=stars(w,'r',lambda x:x)
            center=w.all_world2pix([q],0)[0]
            B=w.all_world2pix(q+np.diag([1/cosine,1])/3600,0)-center
            vals=sample(F,center+offset@B)
            print(ids[k],'CFHT flux/error nmgy',val[0]*noise/scale,noise/scale,'deep flux/error',vals[0]/sc,mad(vals)/sc,'SEP distance',tree.query(center)[0]*.262)
            panel(axes[2,col],F/mad(vals),center,B)
    z=np.array(z)
    print('visits',z[:,0])
    for n in [*sorted(set(nights)),'all']:
        group=z if n=='all' else z[nights==n]
        joint=group.sum(0)/np.sqrt(len(group))
        blank=joint[1:][np.isfinite(joint[1:])]
        print(n,'S/N valid rank median MAD',joint[0],len(blank),(1+sum(blank>=joint[0]))/(1+len(blank)),med(blank),mad(blank))
for ax,l in zip(axes[:,0],['Adopted','With 2010','Later DR10']):ax.set_ylabel(l)
fig.suptitle('CFHT 2004   /   fixed predictions, east right and north up   /   4.92 arcsec panels')
fig.savefig('results/fields.png',dpi=140)

# A1. Transfer a single smooth centroid, including identical processing of controls.
def system(frame):
    k,a,pos,J,sig,f,scale,st,flux=frame
    q=np.array(orbits['0.12']['positions'][k])
    return pos+(q-pred[k])*3600@J,np.diag([1/np.cos(np.deg2rad(q[1])),1])@J,f/mad(f)
maps=[system(frame) for frame in frames]
grid=np.mgrid[-18:19,-18:19].reshape(2,-1).T/10
grid=grid[np.linalg.norm(grid,axis=1)<=1.8]
train=sum(sample(F,x+((offset[:,None,:]+grid).reshape(-1,2)@M)).reshape(len(offset),-1) for x,M,F in maps[1:5])/2
weights=np.maximum(train,0)**2
centers=(weights@grid)/np.maximum(weights.sum(1)[:,None],1e-12)
print('A1 offset, no positive weights',centers[0],sum(weights.sum(1)==0))
fig,axes=plt.subplots(2,6,figsize=(12,4.8),layout='constrained')
zs=[]
for k,(x,M,F) in enumerate(maps):
    q=np.array(orbits['0.12']['positions'][k])
    C=np.array(orbits['0.12']['covariance'][k])
    z=sample(F,x+(offset+centers)@M)
    zs.append(z)
    h=fits.open(root/(rows[k]['utc'][:10]+'.fits'))[0]
    w=WCS(h.header)
    a,s,xy,tree=reduce(h.data)
    sg,f,sc,_,_=stars(w,'r',lambda x:x)
    loc=w.all_world2pix(q+(centers[0]+offset)/3600/[np.cos(np.deg2rad(q[1])),1],0)
    d=sample(f,loc)
    panel(axes[0,k],F,x+centers[0]@M,M)
    axes[0,k].set_title(ids[k]+'   %.2f'%z[0])
    B=w.all_world2pix(q+np.diag([1/np.cos(np.deg2rad(q[1])),1])/3600,0)-w.all_world2pix([q],0)[0]
    panel(axes[1,k],f/mad(d),loc[0],B)
    print(ids[k],'transfer S/N, CFHT nMgy, deep S/N, orbit distances',z[0],z[0]*mad(frames[k][5])/frames[k][6],d[0]/mad(d),*[np.sqrt(centers[0]@np.linalg.inv(C+np.eye(2)*b**2)@centers[0]) for b in [0,.25]])
z=np.array(zs)
for name,stat in [('min',np.minimum(z[0],z[-1])),('six',z.sum(0)/np.sqrt(6))]:
    print('A1',name,stat[0],sum(stat[1:]>=stat[0]),(1+sum(stat[1:]>=stat[0]))/len(stat))
P=np.array(orbits['0.12']['positions'])[1:5]
delta=(P-P.mean(0))*3600*[np.cos(np.deg2rad(P.mean(0)[1])),1]
print('Sep12 expected motion',delta[-1]-delta[0])
print('Sep12 moving vs fixed',z[1:5,0],np.array([sample(F,[x+(centers[0]-d)@M])[0] for (x,M,F),d in zip(maps[1:5],delta)]))

axes[0,0].set_ylabel('CFHT r')
axes[1,0].set_ylabel('Later DR10 r')
fig.suptitle('Exploratory   /   Sep 12 offset applied to all nights   /   east right, north up')
fig.savefig('results/transfer.png',dpi=140)
