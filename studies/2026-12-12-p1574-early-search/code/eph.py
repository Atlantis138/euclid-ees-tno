from common import *
# Resolve right ascension wrap before differencing sigma points.
import frozen
original=frozen.propagate
def continuous(*args,**kwargs):
    pts=original(*args,**kwargs)
    pts[:,:,0]=pts[0,:,0]+(pts[:,:,0]-pts[0,:,0]+180)%360-180
    return pts
frozen.propagate=continuous
fits=read(res/'fits.json')
dates=Time(np.arange(51179.,57392.,3),format='mjd')
with (res/'ephemeris.csv').open('w') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['solution','mjd','ra','dec','major_arcsec','minor_arcsec','PA_east_of_north'])
    for label in 'CABD':
        xy,cv,_=project(fits[label],kernel,dates,'cfht',False)
        e,v=np.linalg.eigh(cv)
        np.savez(root/(label+'.npz'),mjd=dates.mjd,xy=xy,cov=cv)
        for m,x,w,z in zip(dates.mjd,xy,e,v):
            out.writerow([label,int(m),*x.round(8),*np.sqrt(w[::-1]).round(5),round(np.degrees(np.arctan2(*z[:,1]))%180,3)])
        f.flush()
        print(label,xy[0],xy[-1])
