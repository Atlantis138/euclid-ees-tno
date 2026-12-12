import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates
from common import root
def local(key,a,pos,J,sig,px,scale,noise,vals,deepvals,deepnoise,shifted,da,W,q,sg):
    x,y=pos
    yy,xx=np.mgrid[-12:13,-12:13]
    d=map_coordinates(a,[yy+y,xx+x],order=1,cval=np.nan)
    if not np.isfinite(d).all():return
    def fun(p):
        u,v,flux,b,g,h,k=p
        return (d-b-g*xx-h*yy-flux*np.exp(-((xx-u)**2+(yy-v)**2)/(2*(sig*k)**2))).ravel()
    std=noise*scale/np.sqrt(4*np.pi*sig**2)
    fit=least_squares(fun,[0,0,std*3,np.median(d),0,0,1],bounds=([-4,-4,0,-np.inf,-np.inf,-np.inf,.4],[4,4,np.inf,np.inf,np.inf,np.inf,2.4]),loss='soft_l1',f_scale=std)
    dx,dy,amp,b,g,h,k=fit.x
    grid=np.mgrid[-22:23,-22:23].reshape(2,-1).T[:,::-1]*.15
    def cut(img,coords):return map_coordinates(img,coords.T[::-1],order=1,cval=np.nan).reshape(45,45)
    ci=cut(a,pos+grid@J)
    di=cut(da,W.all_world2pix(q+grid/3600/[np.cos(np.deg2rad(q[1])),1],0))
    m=(abs(deepvals[1:]-np.median(deepvals))<3*deepnoise)&np.isfinite(vals[4:])
    print('local',key,'offset',np.round([dx,dy]@np.linalg.inv(J),3),'width ratio',round(k,2),'sky in sigma',np.round([b,g,h]/std,2),'rms',round(np.std(fun(fit.x))/std,2),'static-masked controls',m.sum(),sum(vals[4:][m]>=vals[0]),'ZP',round(22.5+2.5*np.log10(scale),2),'mag',round(22.5-2.5*np.log10(vals[0]),2) if vals[0]>0 else 'undefined')
    np.savez(root/(key+'.diag.npz'),image=ci/std,deep=di,mask=m,xy=pos,J=J,sig=sig,stamp=d/std)
