from measure import *
from scipy.ndimage import median_filter
def measure(img,loc,sig,psf=None,trail=None):
    # Gaussian minus local annular sky, evaluated at fractional pixel phases.
    yy,xx=np.mgrid[-13:14,-13:14].reshape(2,-1)
    values=[];inj=[]
    for u in np.array_split(loc,10):
        x,y=np.rint(u).astype(int).T
        dx=x[:,None]+xx-u[:,0,None];dy=y[:,None]+yy-u[:,1,None]
        d=img[y[:,None]+yy,x[:,None]+xx]
        R=dx**2+dy**2
        weight=np.exp(-.5*R/sig**2)
        weight-=weight.sum(1)[:,None]*((R>100)&(R<169))/((R>100)&(R<169)).sum(1)[:,None]
        values.extend((d*weight).sum(1))
        if psf is not None:
            fake=map_coordinates(psf,[dy+16,dx+16],order=1)
            for mag in [24.36,23.95]:
                injected=d+10**(.4*(22.5-mag))*fake
                inj.append((injected*weight).sum(1))
    return np.array(values),np.array([np.concatenate(inj[i::2]) for i in [0,1]]) if inj else None
def check(r,info):
    key=r['id'];n=r['utc'][:10];b=r['band'][0]
    q=np.array(r['C']['xy']);px=info['px']
    saved=np.load(root/(key+'.diag.npz'))
    pos,J,sig=saved['xy'],saved['J'],float(saved['sig'])
    with fits.open(root/(key+'.fits')) as hs:
        h=min([h for h in hs if h.data is not None],key=lambda h:np.linalg.norm(WCS(h.header).celestial.all_world2pix([q],0)[0]-pos))
        img=h.data.astype('f4')
    deep=fits.open(root/(n+b+'.fits'))[0];W=WCS(deep.header)
    da,db,ds,dxy=extract(deep.data)
    dc=W.all_world2pix([q],0)[0]
    B=W.all_world2pix(q+np.diag([1/np.cos(np.deg2rad(q[1])),1])/3600,0)-dc
    # Register bright stellar pairs directly using local affine solution.
    a,bad,s,xy=extract(img)
    dist,j=cKDTree(xy).query(pos+(dxy-dc)@np.linalg.inv(B)@J)
    flux=sep.sum_circle(da,*dxy.T,8,bkgann=(10,15))[0]
    ok=(dist<2)&inside(a,xy[j],20)&inside(da,dxy,20)&(flux>5)&(flux<150)&(s['flag'][j]==0)&(ds['flag']==0)
    if ok.sum()<3:raise ValueError('stellar pairs')
    ref=dxy[ok];stars=xy[j[ok]];fl=flux[ok]
    sg=med(np.sqrt(ds['a'][ok]*ds['b'][ok]))
    target=np.sqrt((sig*px)**2+(sg*.262)**2)
    sci=sg*.262/px;templ=sig*px/.262
    # Remove isolated spikes using the raw CCD and median of nearest neighbours.
    point=np.rint(pos).astype(int)
    if not inside(a,point,15):raise ValueError('edge')
    x,y=point
    patch=img[y-13:y+14,x-13:x+14]
    noise=mad(patch)
    typical=mad(img[::5,::5])
    if not .45<noise/typical<2:raise ValueError('local noise ratio %.2f'%(noise/typical))
    loc=pos+np.vstack(([0.,0.],off))@J
    dloc=dc+np.vstack(([0.,0.],off))@B
    valid=inside(img,loc,15)&inside(da,dloc,15)
    # Limit work to area of controls.
    x0=max(0,x-400);y0=max(0,y-400)
    subimg=img[y0:y+401,x0:x+401]
    m=median_filter(subimg,3)
    spike=subimg>m+9*typical
    subimg[spike]=m[spike]
    f,_=measure(img,stars,sci);df,_=measure(da,ref,templ)
    unit=med(f/fl);du=med(df/fl)
    assert unit>0 and du>0
    g=np.mgrid[-16:17,-16:17]
    stamps=np.array([map_coordinates(img,g+s0[::-1,None,None],order=1) for s0 in stars])
    stamps-=np.median(stamps[:,np.hypot(*g)>11],axis=1)[:,None,None]
    psf=np.median(stamps/fl[:,None,None],axis=0)
    psf*=unit/measure(psf,np.array([[16.,16.]]),sci)[0][0]
    trail=(curve(float(r['mjd']),1)*3600*[np.cos(np.deg2rad(q[1])),1])@J*float(r['exp'])/86400
    psf=np.mean([map_coordinates(psf,g+16-trail[::-1,None,None]*u,order=1) for u in np.linspace(-.45,.45,10)],0)
    color={'g':.65,'r':0,'i':-.25,'z':-.4}[b]
    raw,sim=measure(img,loc[valid],sci,psf*10**(-.4*color))
    back=measure(da,dloc[valid],templ)[0]/du
    v=np.vstack([raw,sim])/unit-back
    v-=med(v[0,1:])
    noise=mad(v[0,1:])
    w=med(v[1]-v[0])/noise
    out=np.full((3,len(loc)),np.nan)
    out[:,valid]=v/noise
    print(key,'n',len(ref),'width',round(target,2),'native/deep/diff nmgy',round(raw[0]/unit,3),round(back[0],3),round(v[0,0],3),'z',round(out[0,0],2),'expected',round(w,2))
    return out,w
for kind in ['cfht','decam']:
    data={r['id']:r for r in read(Path('config/'+kind+'.json'))}
    groups={}
    for info in read(res/(kind+'-photo.json')):
        try:
            out,w=check(data[info['id']],info)
            groups.setdefault(info['day'][:4],[]).append((info['day'],out,w))
        except Exception as e:print(info['id'],'failed',repr(e))
    for yr,group in groups.items():
        days,z,w=zip(*group)
        days=np.array(days);z=np.array(z);w=np.array(w)
        mask=np.isfinite(z[:,0]).all(0)
        splits=[days==d for d in sorted(set(days))]
        if len(splits)==1 and len(w)>1:splits=[np.arange(len(w))<len(w)//2,np.arange(len(w))>=len(w)//2]
        def joint(m):return np.einsum('i,ijk->jk',w[m],z[m][:,:,mask])/np.linalg.norm(w[m])
        v=joint(np.ones(len(w),bool))
        splits=np.array([joint(m) for m in splits])
        passed=(v>=7)&((splits>=3).sum(0)>=2)
        print('year',kind,yr,'valid',sum(mask)-1,'joint',round(v[0,0],3),'split',splits[:,0,0].round(2),'rank',sum(v[0]>=v[0,0])/sum(mask),'gate pass null/faint/bright',passed[:,1:].sum(1))
