from measure import *
r=next(x for x in read(Path('config/cfht.json')) if x['id']=='862954p')
d=np.array([-.48128176,-.38964375])
q=np.array(r['C']['xy'])
sky=q+d/[np.cos(np.deg2rad(q[1])),1]/3600
h=fits.open(root/'2006-08-20i.fits')[0]
a,_,s,xy=extract(h.data)
w=WCS(h.header)
P=w.all_world2pix(sky+np.vstack(([0.,0.],off))/3600/[np.cos(np.deg2rad(q[1])),1],0)
print('post hoc fitted position',sky,'deep nearest 5sigma SEP arcsec',cKDTree(xy).query(P[0])[0]*.262)
for sig in (1.5,2.,2.5):
    z=sample(gaussian_filter(a,sig),P)
    print(sig,'DR10 i S/N',(z[0]-med(z))/mad(z))
for key in 'ABCD':
    delta=(sky-r[key]['xy'])*3600*[np.cos(np.deg2rad(sky[1])),1]
    print(key,delta,'distance adding 0.25 arcsec',np.sqrt(delta@np.linalg.inv(r[key]['cov']+np.eye(2)*.25**2)@delta))
