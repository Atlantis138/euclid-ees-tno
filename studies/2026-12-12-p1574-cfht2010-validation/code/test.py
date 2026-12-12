from get import root,cfg,json,Path
import numpy as np,sep
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib.pyplot as plt
base=Path('../../archive/euclid-ees/subaru/des/results/cfht')
rows=json.load(open(base/'large-2010/cfht-2010-large-crops.json'))
pred=np.array([[r['ra_deg'],r['dec_deg']] for r in rows])
legacy=np.load(base/'header-2010/reference.npy')
g=np.genfromtxt(root/'gaia.csv',delimiter=',',skip_header=1)
g=g[np.isfinite(g[:,1:5]).all(1)]
gaia=g[:,1:3]+(cfg['epoch']-2016)*g[:,3:5]/3.6e6/np.c_[np.cos(np.deg2rad(g[:,2])),np.ones(len(g))]
px=cfg['pixel']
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
    col={'r':3,'i':4,'z':5}[band]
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
# A2 Legacy offsets from the previous run, for comparison only
ref=np.array([[-85.48472,-110.88276],[-84.99305,-108.92551],[-78.21668,-113.52330],[-79.15505,-115.49090],[-70.22171,-52.51420]])
frames=[]
for k,r in enumerate(rows):
    p=r['productID']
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
    off=np.linalg.norm(v-ref[k])*px
    edge=min(*pos,*(a.shape[::-1]-pos-1))
    print(p,'Gaia stars, LOO, delta, edge, shift',len(set(j[m])),err,off,edge,v)
    sig,f,scale,st,flux=stars(w,'i',lambda x:x+(x-t)@beta[:2]+v)
    if len(set(j[m]))<6 or err>.2 or off>.35 or edge<4*sig+2:continue
    J=(w.all_world2pix(pred[k]+np.eye(2)/3600,0)-t)@(np.eye(2)+beta[:2])
    frames.append((k,a,pos,J,sig,f,scale,st,flux))
assert [u[0] for u in frames]==[0,1,2,3]
rng=np.random.default_rng(cfg['seed'])
N=cfg['n']
ang=rng.uniform(0,2*np.pi,N)
offset=np.c_[np.cos(ang),np.sin(ang)]*np.sqrt(rng.uniform(8**2,60**2,(N,1)))
def centroid(img,center,sig):
    x,y=np.round(center).astype(int)
    yy,xx=np.mgrid[y-7:y+8,x-7:x+8]
    cut=img[yy,xx]
    def residual(q):
        u,l,amp,sky=q
        return (sky+amp*np.exp(-((xx-u)**2+(yy-l)**2)/(2*sig**2))-cut).ravel()
    return least_squares(residual,[*center,150,0],bounds=([*(center-5.347),0,-np.inf],[*(center+5.347),np.inf,np.inf])).x[:2]
models=[]
fl=[];errors=[];centers=[];controls=[];responses=[]
for k,a,pos,J,sig,f,scale,st,flux in frames:
    noise=mad(f)/scale
    obs=sample(f,[pos])[0]/scale
    measured=pred[k]+(centroid(a,pos,sig)-pos)@np.linalg.inv(J)/3600
    centers.append(measured)
    print(k,'flux, noise, S/N, centroid, residual arcsec',obs,noise,obs/noise,measured,(measured-pred[k])*3600)
    fl.append(obs);errors.append(noise)
    loc=pos+offset@J
    assert loc.min()>20 and (np.array(a.shape[::-1])-loc).min()>20
    controls.append(sample(f,loc)/scale)
    # Empirical PSF per nanomaggy. Align stars, subtract outer sky, median stack.
    grid=np.mgrid[-13:14,-13:14]
    patches=np.array([map_coordinates(a,grid+q[::-1,None,None],order=3,prefilter=False)/mag for q,mag in zip(st,flux)])
    patches-=np.median(patches[:,np.hypot(*grid)>10],axis=1)[:,None,None]
    psf=np.median(patches,axis=0)
    # Restore original matched response after interpolation of stars.
    psf*=scale/(gaussian_filter(psf,sig)[13,13]*4*np.pi*sig**2)
    trail=(pred[3]-pred[0])*3600@J*float(rows[k]['time_exposure'])/((rows[3]['mjd_utc']-rows[0]['mjd_utc'])*86400)
    # Apply linear filter to isolated injections then add to filtered sky.
    blurred=np.mean([map_coordinates(psf,grid+13-trail[::-1,None,None]*u,order=3) for u in np.linspace(-.45,.45,10)],axis=0)
    models.append((psf,blurred))
    response=gaussian_filter(blurred,sig)*4*np.pi*sig**2/scale
    phase=loc-np.floor(loc)
    # Bilinear sampling of filtered pixel grid at injected centres.
    R=np.zeros(N)
    for dx in [0,1]:
        for dy in [0,1]:
            R+=np.prod(1-abs(phase-[dx,dy]),axis=1)*map_coordinates(response,(13+np.array([dx,dy])-phase).T[::-1],order=3)
    responses.append(R)
    print('trail pixels / median response',trail,med(R))
errors=np.array(errors)
wt=1/errors**2
def score(x):
    return np.array([np.tensordot(wt[q],x[q],axes=1)/np.sqrt(wt[q].sum()) for q in [slice(None),slice(2),slice(2,None)]])
def magnitude(x):return 22.5-2.5*np.log10(x)
print('target joint, early, late S/N and i',score(np.array(fl)),magnitude(np.average(fl,weights=wt)))
print('motion predicted, measured',(pred[3]-pred[0])*3600,(centers[-1]-centers[0])*3600)
controls=np.array(controls)
responses=np.array(responses)
rates=[]
for mag in [None]+cfg['i']:
    ampl=0 if mag is None else 10**(.4*(22.5-mag))
    z=score(controls+responses*ampl)
    recovered=(z>=[[7],[3],[3]]).all(0)
    print('i, recovered, joint losses, split-only losses, joint quantiles',mag,sum(recovered),sum(z[0]<7),sum((z[0]>=7)&~recovered),np.percentile(z[0],[16,50,84]))
    rates.append(recovered.mean())
    if mag is None:print('blank max, >=target',max(z[0]),sum(z[0]>=score(np.array(fl))[0]))
fig,axes=plt.subplots(1,4,figsize=(11,3.2),layout='constrained')
mean=np.mean(centers,axis=0)
for ax,band in zip(axes,cfg['bands']):
    h=fits.open(root/(band+'.fits'))[0]
    w=WCS(h.header)
    a,s,xy,tree=reduce(h.data)
    sig,f,scale,_,_=stars(w,band,lambda x:x)
    points=w.all_world2pix(np.vstack([pred[:4],mean]),0)
    blank=sample(f,w.all_world2pix(mean+offset/3600,0))/scale
    noise=mad(blank)
    flux=sample(f,points)/scale-med(blank)
    print(band,'nearest SEP arcsec',tree.query(points)[0]*.262,'flux nMgy',flux,'sigma',noise,'S/N',flux/noise,'3sigma conservative mag',magnitude(max(0,max(flux))+3*noise))
    x,y=points[-1]
    cut=map_coordinates(f,np.mgrid[-20:21,-20:21]+np.array([y,x])[:,None,None],order=1)
    assert np.isfinite(cut).all() and np.all(sample(a,points)!=0)
    ax.imshow((cut/scale-med(blank))/noise,origin='lower',cmap='gray',vmin=-3,vmax=5,extent=(-5.37,5.37,-5.37,5.37))
    ax.add_patch(plt.Circle((0,0),1,fill=False,color='orange'))
    ax.set_title('Legacy DR10  '+band)
    ax.set_xticks([-4,0,4]);ax.set_yticks([-4,0,4])
    ax.set_xlabel('arcsec')
ax=axes[3]
ax.plot(cfg['i'],100*np.array(rates[1:]),'o-',color='teal')
ax.axhline(95,color='gray',ls=':')
ax.set(xlabel='Injected i (mag)',ylabel='Recovered (%)',ylim=(-3,103),title='CFHT   /   1,000 sites')
fig.savefig('results/checks.png',dpi=155)

# A1. Use a common sky translation for all exposures and a common
# interpolation rule for both motion models, including no injection.
grid=np.mgrid[-6:7,-6:7].reshape(2,-1).T/10
L=len(grid)
fixed=pred[:4].mean(0)
amplitude=10**(.4*(22.5-cfg['i'][0]))
raw=[];moving=[];static=[]
for k,a,pos,J,sig,f,scale,st,flux in frames:
    delta=(fixed-pred[k])*3600@J
    positions=pos+np.vstack(([0.,0.],offset))@J
    origin=np.rint(positions).astype(int)
    phase=positions-origin
    G=np.mgrid[-19:20,-19:20]
    stamps=a[origin[:,1,None,None]+G[0],origin[:,0,None,None]+G[1]]
    queries=19+phase[:,None,:]+np.vstack((grid@J,grid@J+delta))
    def read(stack):
        F=gaussian_filter(stack,(0,sig,sig))*4*np.pi*sig**2/scale
        return map_coordinates(F,[np.broadcast_to(np.arange(N+1)[:,None],queries.shape[:2]),queries[:,:,1],queries[:,:,0]],order=1)
    raw.append(read(stamps))
    for model,extra,dest in [(models[k][0],delta,static),(models[k][1],np.zeros(2),moving)]:
        inject=map_coordinates(model,13+G[:,None,:,:]-(phase+extra).T[::-1,:,None,None],order=3)
        dest.append(read(stamps+amplitude*inject))
raw=np.array(raw)
def stats(samples):
    z=score(samples[:,:,L//2])
    joint=score(samples)[0]
    return (z>=[[7],[3],[3]]).all(0),joint[:,:L].max(1)-joint[:,L:].max(1),joint
_,dif,joint=stats(raw)
print('A1 target moving max, stationary max, difference, offsets',joint[0,:L].max(),joint[0,L:].max(),dif[0],grid[joint[0,:L].argmax()],grid[joint[0,L:].argmax()])
for name,data in [('stationary',static),('moving',moving),('control',raw)]:
    gate,d,_=stats(np.array(data)[:,1:])
    print(name,'gate, delta>=target, both, delta quantiles',gate.sum(),(d>=dif[0]).sum(),(gate&(d>=dif[0])).sum(),np.percentile(d,[16,50,84]))
for mag in cfg['i']:
    test=raw+(np.array(moving)-raw)*10**(.4*(cfg['i'][0]-mag))
    print('pixel linear scaling',mag,stats(test[:,1:])[0].sum())
