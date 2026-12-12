from measure import *
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
def regress(d,B):
    inv=np.linalg.pinv(B)
    v=d@inv.T
    initial=v.copy()
    for _ in range(3):
        err=d-v@B.T
        noise=1.4826*np.median(abs(err-np.median(err,axis=1)[:,None]),axis=1)
        mask=abs(err)>6*noise[:,None]
        v=(d-err*mask)@inv.T
    return initial,v,mask,noise
fig,ax=plt.subplots(2,3,figsize=(10,6),layout='constrained')
for r in read(Path('config/cfht.json')):
    key=r['id']
    path=root/(key+'.diag.npz')
    if not path.exists():continue
    snap=np.load(path)
    pos,J,sig=snap['xy'],snap['J'],float(snap['sig'])
    q=np.array(r['C']['xy'])
    with fits.open(root/(key+'.fits')) as hdus:
        h=min([h for h in hdus if h.data is not None],key=lambda h:np.linalg.norm(WCS(h.header).all_world2pix([q],0)[0]-pos))
        d=h.data.astype('f4')
    pts=pos+np.vstack(([0,0],off))@J
    good=inside(d,pts,13)&np.r_[True,snap['mask']]
    if not good[0]:continue
    yy,xx=np.mgrid[-12:13,-12:13].reshape(2,-1)
    # Native pixels, centered on the nearest pixel at each location.
    X,Y=np.rint(pts[good]).astype(int).T
    stamp=d[Y[:,None]+yy,X[:,None]+xx].astype(float)
    B=np.c_[np.ones(len(xx)),xx,yy,np.exp(-.5*(xx**2+yy**2)/sig**2)]
    init,v,mask,noise=regress(stamp,B)
    ok=(noise>.5*med(noise))&(noise<2*med(noise))
    norm=mad(v[ok,3])
    print(key,h.name,'N',sum(ok),'local sky noise/median',round(noise[0]/med(noise),2),'unclipped/clipped SN',np.round([init[0,3]/norm,v[0,3]/norm],2),'clipped',mask[0].sum(),'rank',np.mean(v[ok,3]>=v[0,3]))
    if key=='862954p':
        img=(stamp[0]-B[:,:3]@v[0,:3])/noise[0]
        def fun(p):
            u,l,k,amp,b=p
            return (img-b-amp*np.exp(-((xx-u)**2+(yy-l)**2)/(2*sig**2*k**2)))[~mask[0]]
        fit=least_squares(fun,[0,0,1,3,0],bounds=([-6,-6,.5,0,-3],[6,6,2,20,3]))
        delta=(fit.x[:2]+np.rint(pos)-pos)@np.linalg.inv(J)
        print('2006 fit',fit.x,'offset',delta,'pixel spike',max(img),'largest removed',np.c_[xx,yy][mask[0]],'model width pix',sig)
        for i,(im,title) in enumerate([(img,'CFHT i • native pixels'),(np.where(mask[0],np.nan,img),'After outlier mask'),(snap['deep']/mad(snap['deep']),'DR10 i • sky coordinates')]):
            ax[0,i].imshow(im.reshape(25,25) if i<2 else im,cmap='gray',origin='lower',vmin=-2,vmax=4)
            ax[0,i].set_title(title)
            if i<2:ax[0,i].add_patch(plt.Circle(12+pos-np.rint(pos),4,fill=False,color='orange'))
            else:ax[0,i].add_patch(plt.Circle((22,22),5,fill=False,color='orange'))
    if key.startswith('174173'):
        i=int(key[-2])-6
        ax[1,i].imshow(snap['image'],cmap='gray',origin='lower',vmin=-2,vmax=3)
        ax[1,i].add_patch(plt.Circle((22,22),5,fill=False,color='orange'))
        ax[1,i].set_title('2014 r • '+key)
for a in ax.flat:a.set_xticks([]);a.set_yticks([])
fig.savefig(res/'diagnostics.png',dpi=150)
