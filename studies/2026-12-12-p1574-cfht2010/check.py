from fetch import base,rows
import sep, numpy as np
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.wcs import WCS
cat=np.load(base.parent/'header-2010/reference.npy')
allcat=cat
from scipy.optimize import least_squares
safe=[]
import matplotlib.pyplot as plt
fig,axes=plt.subplots(2,4,figsize=(9,5))
cat=cat[(cat[:,-1]==1)&(cat[:,4]>3)&(cat[:,4]<240)]
med=np.median
out=[]
for r in rows:
    p=r['productID']
    for h in fits.open('/tmp/'+p+'.fits'):
        if h.data is None: continue
        w=WCS(h.header)
        t=w.all_world2pix([[r['ra_deg'],r['dec_deg']]],0)[0]
        a=h.data.astype('f4')
        if not np.all((t>0)&(t<a.shape[::-1])):continue
        b=sep.Background(a)
        a-=b.back()
        s=sep.extract(a,5,err=b.globalrms)
        xy=np.c_[s['x'],s['y']]
        c=w.all_world2pix(cat[:,:2],0)
        d=(xy[:,None]-c).reshape(-1,2)*.187
        d=d[np.linalg.norm(d,axis=1)<30]
        bins,n=np.unique(np.round(d),axis=0,return_counts=True)
        v=bins[n.argmax()]/.187
        tree=cKDTree(xy)
        for _ in range(3):
            dist,j=tree.query(c+v)
            m=dist*.187<1.5
            v=med(xy[j[m]]-c[m],axis=0)
        err=med(dist[m])*.187
        print(p,h.name,'matches',m.sum(),'shift_pix',v,'residual_arcsec',err)
        X=np.c_[c-t,np.ones(len(c))]
        for radius in [1.,.6,None]:
            A=X[m]
            beta=np.linalg.lstsq(A,xy[j[m]]-c[m],rcond=None)[0]
            if radius:
                dist,j=tree.query(c+X@beta)
                m=dist*.187<radius
        v=beta[-1]
        res=xy[j[m]]-c[m]-A@beta
        err=med(np.linalg.norm(res,axis=1)/(1-np.diag(A@np.linalg.pinv(A))))*.187
        print('affine',m.sum(),v,np.linalg.norm(v)*.187,err)
        if m.sum()<5 or err>=.5:continue
        stars=s[j[m]]
        sig=med(np.sqrt(stars['a']*stars['b']))
        f=gaussian_filter(a,sig)*4*np.pi*sig**2
        def sample(x):
            return map_coordinates(f,x.T[::-1],order=1)
        zp=22.5+2.5*np.log10(sample(xy[j[m]])/cat[m,4])
        noise=1.4826*med(abs(f-med(f)))
        z=sample(np.array([t,t+v]))/noise
        exp=10**(.4*(med(zp)-24.11))/noise
        print('seeing ZP MAD noise raw corrected expected',sig*2.355*.187,med(zp),med(abs(zp-med(zp))),noise,*z,exp)
        grid=np.mgrid[-6:7,-6:7].reshape(2,-1).T
        blanks=sample(t+v+grid[grid.any(axis=1)]*5/.187)/noise
        out.append([*z,exp,*blanks])
        pos=t+v
        edge=min(*pos,*(a.shape[::-1]-pos-1))
        print('edge',edge)
        if edge<4*sig+2:continue
        safe.append(out[-1])
        for i,pt in enumerate([t,pos]):
            ax=axes[i,len(safe)-1]
            g=np.mgrid[-13:14,-13:14]
            ax.imshow(map_coordinates(f/noise,g+pt[::-1,None,None],order=1),origin='lower',vmin=-3,vmax=6,cmap='gray')
            ax.add_patch(plt.Circle((13,13),4.5,fill=False,color='orange'))
            ax.set_xticks([])
            ax.set_yticks([])
            if not i:ax.set_title(p)
            if len(safe)==1:ax.set_ylabel(['Header','Affine'][i])
        x,y=np.round(pos).astype(int)
        cut=a[y-7:y+8,x-7:x+8]
        yy,xx=np.mgrid[y-7:y+8,x-7:x+8]
        def residual(q):
            u,l,amp,sky=q
            return (sky+amp*np.exp(-((xx-u)**2+(yy-l)**2)/(2*sig**2))-cut).ravel()
        fit=least_squares(residual,[*pos,150,0],bounds=([*(pos-5.347),0,-np.inf],[*(pos+5.347),np.inf,np.inf]))
        offset=np.linalg.solve((np.eye(2)+beta[:2]).T,fit.x[:2]-pos)
        sky=w.all_pix2world([t,t+offset],0)*3600
        if len(safe)==1:origin=sky[0]
        print('predicted and measured relative arcsec',sky-origin,'nearest catalog',min(np.linalg.norm(allcat[:,:2]*3600-sky[0],axis=1)))
if out:
    raw,z,e,*controls=np.array(out).T
    norm=np.linalg.norm(e)
    print('joint raw corrected expected',raw@e/norm,z@e/norm,norm)
    blank=np.array(controls)@e/norm
    print("controls median robust sigma max",med(blank),1.4826*med(abs(blank-med(blank))),max(blank))
    for label,sub in [('edge-safe',safe)]:
        raw,z,e,*controls=np.array(sub).T
        norm=np.linalg.norm(e)
        blank=np.array(controls)@e/norm
        print(label,'raw corrected expected r-equiv',raw@e/norm,z@e/norm,norm,24.36-2.5*np.log10(z@e/norm**2))
        print('controls median robust sigma max',med(blank),1.4826*med(abs(blank-med(blank))),max(blank))
fig.suptitle('P1-574 candidate   /   CFHT i   /   2010-11-05     •     5 arcsec per panel, matched filter')
fig.tight_layout()
fig.savefig('comparison.png',dpi=150)
