from common import *
from astropy.io import fits
from astropy.wcs import WCS
import sep,warnings
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline
from astropy.wcs import FITSFixedWarning
warnings.filterwarnings('ignore',category=FITSFixedWarning)
med=np.median
def mad(a):return med(abs(a-med(a)))*1.4826
def sample(a,x):return map_coordinates(a,x.T[::-1],order=1,cval=np.nan)
rng=np.random.default_rng(cfg['seed'])
N=cfg['blanks']
ang=rng.uniform(0,2*np.pi,N)
off=np.c_[np.cos(ang),np.sin(ang)]*np.sqrt(rng.uniform(64,3600,(N,1)))
ep=np.load(root/'C.npz')
curve=CubicSpline(ep['mjd'],np.c_[np.unwrap(ep['xy'][:,0],period=360),ep['xy'][:,1]])
def extract(a):
    a=a.astype('f4')
    bad=~np.isfinite(a)|(a==0)
    a[bad]=0
    b=sep.Background(a,mask=bad)
    a-=b.back()
    s=sep.extract(a,5,err=b.globalrms,mask=bad)
    return a,bad,s,np.c_[s['x'],s['y']]
def inside(a,x,margin):return np.minimum(x,np.array(a.shape[::-1])-1-x).min(axis=-1)>margin
def frame(r,h):
    day=r['utc'][:10];band=r['band'][0]
    q=np.array(r['C']['xy'])
    w=WCS(h.header).celestial
    px=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600
    t=w.all_world2pix([q],0)[0]
    if not inside(h.data,t,-45/px):raise ValueError('outside header by >45 arcsec')
    g=np.genfromtxt(root/(day+'.csv'),delimiter=',',skip_header=1)
    g=g[np.isfinite(g[:,1:5]).all(1)]
    gaia=g[:,1:3]+(Time(day).jyear-2016)*g[:,3:5]/3.6e6/np.c_[np.cos(np.deg2rad(g[:,2])),np.ones(len(g))]
    c=w.all_world2pix(gaia,0)
    a,bad,s,xy=extract(h.data)
    d=(xy[:,None]-c).reshape(-1,2)*px
    bins,n=np.unique(np.round(d[np.linalg.norm(d,axis=1)<42]),axis=0,return_counts=True)
    if not len(n):raise ValueError('no matches')
    v=bins[n.argmax()]/px
    tree=cKDTree(xy)
    X=np.c_[c-t,np.ones(len(c))]
    beta=np.vstack((np.zeros((2,2)),v))
    for radius in [1.6,1.6,1.2,.7,.5]:
        dist,j=tree.query(c+X@beta)
        m=dist*px<radius
        A=X[m]
        if len(set(j[m]))<6:raise ValueError('only %d unique stars'%len(set(j[m])))
        beta=np.linalg.lstsq(A,xy[j[m]]-c[m],rcond=None)[0]
    residual=xy[j[m]]-c[m]-A@beta
    err=med(np.linalg.norm(residual,axis=1)/(1-np.diag(A@np.linalg.pinv(A))))*px
    if not err<=.2:raise ValueError('LOO %.3f'%err)
    pos=t+beta[-1]
    ss=s[j[m]]
    sig=med(np.sqrt(ss['a']*ss['b']))
    edge=min(*pos,*(np.array(a.shape[::-1])-1-pos))
    if edge<=4*sig+2:raise ValueError('Gaia edge %.1f pix'%edge)
    J=(w.all_world2pix(q+np.diag([1/np.cos(np.deg2rad(q[1])),1])/3600,0)-t)@(np.eye(2)+beta[:2])
    deep=fits.open(root/(day+band+'.fits'))[0]
    W=WCS(deep.header)
    da,db,ds,dxy=extract(deep.data)
    dc=W.all_world2pix(gaia[m],0)
    dd,jj=cKDTree(dxy).query(dc)
    star=xy[j[m]];ref=dxy[jj]
    flux=sep.sum_circle(da,*ref.T,8,bkgann=(10,15))[0]
    keep=(dd<2)&(flux>3)&(flux<250)&inside(a,star,18)&inside(da,ref,18)&(ss['flag']==0)
    if keep.sum()<3:raise ValueError('only %d stellar calibrators'%keep.sum())
    sg=med(np.sqrt(ds['a'][jj[keep]]*ds['b'][jj[keep]]))
    f=gaussian_filter(a,sig)*4*np.pi*sig**2
    F=gaussian_filter(da,sg)*4*np.pi*sg**2
    scales=sample(f,star[keep])/flux[keep]
    scale=med(scales);deep_scale=med(sample(F,ref[keep])/flux[keep])
    if not (scale>0 and deep_scale>0 and mad(scales)<.4*scale):raise ValueError('unstable photometry')
    shifted=np.vstack([pos]+[t2+(t2-t)@beta[:2]+beta[-1] for l in 'ABD' for t2 in w.all_world2pix([r[l]['xy']],0)]+[pos+off@J])
    vals=sample(f,shifted)/scale
    vals[~inside(a,shifted,4*sig+2)|(sample(gaussian_filter(bad.astype('f4'),sig),shifted)>.02)]=np.nan
    if not np.isfinite(vals[0]):raise ValueError('bad prediction pixel')
    deepvals=sample(F,W.all_world2pix(q+np.vstack(([0,0],off))/3600/[np.cos(np.deg2rad(q[1])),1],0))/deep_scale
    deepz=(deepvals[0]-med(deepvals))/mad(deepvals)
    noise=mad(f)/scale
    # Empirical stellar response to a trailed source, normalized to point calibration.
    rate=curve(float(r['mjd']),1)*3600*np.array([np.cos(np.deg2rad(q[1])),1])
    trail=rate@J*float(r['exp'])/86400

    response=np.mean([med(sample(f,star[keep]+u*trail)/flux[keep])/scale for u in np.linspace(-.45,.45,10)])
    color={'g':.65,'r':0,'i':-.25,'z':-.4}[band]
    weight=response*10**(-.4*color)/noise
    print(r['id'],len(A),round(err,3),'edge',round(edge),'cal',keep.sum(),'S/N CABD',np.round(vals[:4]/noise,2),'deep',round(deepz,2),'exp',round(weight*10**(-.4*1.86),2))
    from diag import local
    local(r['id'],a,pos,J,sig,px,scale,noise,vals,deepvals,mad(deepvals),shifted,da,W,q,sg)
    return dict(id=r['id'],day=day,n=int(len(A)),loo=err,px=px,edge=edge,stars=int(keep.sum()),scatter=mad(scales)/scale,deep=deepz,weight=weight,z=vals/noise)
def process(kind):
    data=read(Path('config/'+kind+'.json'))
    good=[];failed={}
    for r in data:
        errors=[]
        try:
            with fits.open(root/(r['id']+'.fits')) as hdus:
                for h in hdus:
                    if h.data is None:continue
                    try:
                        good.append(frame(r,h));break
                    except Exception as e:errors.append(str(e))
                else:raise ValueError(str(errors))
        except Exception as e:
            failed[r['id']]=str(e);print(r['id'],str(e))
    save(res/(kind+'-rejects.json'),failed)
    if not good:return
    zz=np.array([x.pop('z') for x in good])
    np.save(root/(kind+'-z.npy'),zz)
    for x,z in zip(good,zz):x['snCABD']=[float(v) if np.isfinite(v) else None for v in z[:4]]
    save(res/(kind+'-photo.json'),good)
if __name__=='__main__':process(sys.argv[1])
