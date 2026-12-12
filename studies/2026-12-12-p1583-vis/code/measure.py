from get import *
import sep,csv
control='control' in sys.argv
if control:rows.update(json.load(open('results/control.json')))
loc=json.load(open('results/'+('controls' if control else 'loc')+'.json'))
def measure(k):
 m,i,x,y,e=loc[k]
 z=np.load(W/(k+'.npz'));u,v=float(z['x']),float(z['y'])
 im,r,f=z['ar'];bad=(f.astype(int)&~(1<<24)!=0)|(r<=0)|~np.isfinite(im+r)
 ix,iy=round(u),round(v)
 sl=np.s_[max(0,iy-25):iy+26,max(0,ix-25):ix+26]
 bg=np.nanmedian(np.where(bad[sl],np.nan,im[sl]))
 a=np.where(bad,0,im-bg);err=np.where(bad,1e20,r)
 X,Y,flags=sep.winpos(a,[u],[v],.8,mask=bad)
 xx,yy=X[0],Y[0]
 if not np.isfinite(xx+yy):xx,yy=u,v
 b,c=round(xx),round(yy)
 nb=bad[c-2:c+3,b-2:b+3].sum()
 def sn(x,y):
  F,E,_=sep.sum_circle(a,[x],[y],3,err=err,mask=bad)
  return round(F[0]/E[0],2)
 h=fits.Header.fromstring(read(k,3*i).decode())
 ra,de=WCS(h).all_pix2world(x+xx-u,y+yy-v,0)
 dx,dy=(np.array([ra,de])-rows[k]['pos'])*[3582,3600]
 return [k,round((rows[k]['jd']-p[0,0])*24,4),round(m,1),nb,flags[0],sn(u,v),sn(xx,yy),round(dx,3),round(dy,3),float(ra),float(de)]
with open('results/'+('checks' if control else 'vis')+'.csv','w') as file:
 w=csv.writer(file);w.writerow('ID hours margin bad flag forced snr east north ra dec'.split())
 for k in sorted(loc):
  if type(loc[k])==list and loc[k][0]>=0:w.writerow(measure(k))
