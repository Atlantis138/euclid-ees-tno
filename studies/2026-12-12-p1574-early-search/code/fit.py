from common import *
from scipy.linalg import block_diag
from astropy.coordinates import get_body_barycentric
solar_system_ephemeris.set(str(kernel))
old=read(base/'joint/refit.json')
data=[dict(r,site='subaru',sigma_arcsec=.08) for r in csv.DictReader(open(sub/'results/subaru_astrometry.csv')) if r['peak']=='1']+rf.archived_added(arg)
limits=[len(data)]
for extra in [rf.rows_f1(),[cfg['normal']],[r for r in read(base/'cfht/fit-joint/added.json') if r['utc'].startswith('2017')]]:
    data+=extra
    limits.append(len(data))
t=Time([r['utc'] for r in data])
sites=np.array([r['site'] for r in data])
sky=np.array([[float(r[k]) for k in ['ra_deg','dec_deg']] for r in data])
scale=np.c_[np.cos(np.deg2rad(sky[:,1])),np.ones(len(data))]*3600
state,modern,y,V,meta,*_=model('P1-574',False,'2023-12-31T01:33:00',sub/'results/horizons',return_problem=True)
t0=meta['t0_tdb']
dyn=prepare_dynamics(t0,Time(np.r_[t.tdb.jd,t0+1.1,t0-1.1],format='jd',scale='tdb'))[:4]+(np.array([topocenter(x,SITES[s]) for x,s in zip(t,sites)]),)
C=block_diag(V,np.diag([r['sigma_arcsec']**2 for r in data])+.04**2*np.outer(sites=='subaru',sites=='subaru'))
names=np.array(['Euclid-2023']*(len(y)-1)+['DECam-2023']+[r['utc'][:10] for r in data])
def physical(p):return np.concatenate(state(p[:5],p[5]*RV_SCALE))
def calc(p):
    h=np.diag([2e-4,2e-4,2e-5,2e-5,1e-4,2e-5])
    grid=np.vstack([p,p+h,p-h])
    a=np.array([modern(q[:5],q[5]*RV_SCALE)-y for q in grid])
    b=(propagate([physical(q) for q in grid],t0,t,dynamics=dyn)-sky)*scale
    r=np.concatenate([a,b],axis=1)
    return r[0],np.moveaxis((r[1:7]-r[7:])/(2*np.diag(h)[:,None,None]),0,-1)
def fit(mask,guess):
    p=np.array(guess)
    L=np.linalg.inv(np.linalg.cholesky(C[mask][:,mask]))
    for i in range(9):
        r,J=calc(p)
        z=L@r[mask]
        H=(L@J[mask].reshape(mask.sum(),-1)).reshape(-1,6)
        cov=np.linalg.inv(H.T@H)
        dp=-cov@H.T@z.ravel()
        if np.linalg.norm(H@dp)<1e-4:break
        p+=dp
    else:raise ValueError('convergence')
    pred=np.sqrt(np.diag(C)[:,None]+np.einsum('ijk,kl,ijl->ij',J,cov,J))
    return p,cov,float((z*z).sum()),r,pred
sun=lambda dt:get_body_barycentric('sun',Time(t0+dt,format='jd',scale='tdb')).xyz.to_value(u.au)
origin=sun(0);vel=(sun(.01)-sun(-.01))/.02
def elem(x):
    c,s=np.cos(np.deg2rad(23.439291111)),np.sin(np.deg2rad(23.439291111))
    R=np.array([[1,0,0],[0,c,s],[0,-s,c]])
    r,v=R@(x[:3]-origin),R@(x[3:]-vel)
    norm=np.linalg.norm
    h=np.cross(r,v);n=np.cross([0,0,1],h)
    ev=np.cross(v,h)/GM-r/norm(r);e=norm(ev)
    a=1/(2/norm(r)-v@v/GM)
    E=np.arctan2(r@v/np.sqrt(GM*a),1-norm(r)/a)
    return [a,e,*np.degrees([np.arccos(h[2]/norm(h)),np.arctan2(n[1],n[0])%(2*np.pi),np.arctan2(np.cross(n,ev)@h/norm(h),n@ev)%(2*np.pi),(E-e*np.sin(E))%(2*np.pi)])]
summary={}
for label,end in zip('ABCD',limits):
    use=np.arange(len(names))<len(y)+end
    p,c,chi,r,err=fit(use,old['fit_parameters'])
    states=np.array([physical(q) for q in np.vstack([p,p+np.linalg.cholesky(c).T,p-np.linalg.cholesky(c).T])])
    el=np.array(list(map(elem,states)))
    ec=(el[1:7]-el[7:])/2
    if label=='A':assert abs(chi-old['chi2'])<.01 and abs(el[0,0]-old['elements']['a_au'])<1e-5
    print(label,chi,2*use.sum()-6,el[0],np.linalg.norm(ec,axis=0))
    summary[label]=dict(chi2=chi,dof=int(2*use.sum()-6),elements=el[0].tolist(),sigma=np.linalg.norm(ec,axis=0).tolist(),element_covariance=(ec.T@ec).tolist(),groups=names[use].tolist(),residuals=r[use].tolist(),t0_tdb=t0,symmetric_states=states.tolist(),alternatives={})
    save(res/'fits.json',summary)
with open(res/'holdout.csv','w') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow(['group','n','max_offset_arcsec','max_abs_axis_sigma','delta_chi2'])
    for group in np.unique(names):
        ix=names==group
        _,_,ch,rr,ee=fit(~ix,p)
        row=[group,ix.sum(),max(np.linalg.norm(rr[ix],axis=1)),np.max(abs(rr[ix]/ee[ix])),chi-ch]
        print(row);w.writerow(row)
