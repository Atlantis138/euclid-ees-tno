from common import *
for kind in sys.argv[1:]:
    good=read(res/(kind+'-photo.json'))
    zz=np.load(root/(kind+'-z.npy'))
    years=np.array([x['day'][:4] for x in good])
    for year in sorted(set(years)):
        sel=years==year
        z=zz[sel]
        dates=np.array([x['day'] for x in good])[sel]
        w=np.array([x['weight'] for x in good])[sel]
        valid=np.isfinite(z[:,4:]).all(0)
        splits=[dates==day for day in sorted(set(dates))]
        if len(splits)==1 and len(w)>1:splits=[np.arange(len(w))<len(w)//2,np.arange(len(w))>=len(w)//2]
        def score(v):
            return np.array([w[ix]@v[ix]/np.linalg.norm(w[ix]) for ix in [np.ones(len(w),bool)]+splits])
        obs=score(z[:,:4])
        def recovery(m):
            # Linear filter, paired translated backgrounds. No independent detection classification.
            v=z[:,4:][:,valid]+(0 if m is None else w[:,None]*10**(.4*(22.5-m)))
            a=score(v)
            joint=a[0]>=7
            two=(a[1:]>=3).sum(0)>=2
            return a[0],int((joint&two).sum()),int((~joint).sum()),int((joint&~two).sum())
        null=recovery(None)[0]
        print(kind,year,'N',len(w),'joint CABD',obs[0].round(3),'groups C',obs[1:,0].round(3),'controls',len(null),'rank',(1+sum(null>=obs[0,0]))/(1+len(null)))
        for mag in [None,24.36,23.95]:
            v=recovery(mag)
            print(mag,'pass, joint losses, split losses',*v[1:])
