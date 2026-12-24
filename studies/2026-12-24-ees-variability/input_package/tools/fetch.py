"""Read public IRSA Euclid DR1 VIS_QUAD byte ranges. No upload.
Default is a dry-run. The result is uncalibrated-for-this-study cutouts,
not measured fluxes. Use the per-file WCS, do not trust guessed pixels.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen,Request
from collections import Counter
import argparse,csv,json,os,re,time
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

NX,NY=2048,2066
HS=8640
STRIDE=HS+((NX*NY*4+2879)//2880)*2880
EXPECTED=17280+432*STRIDE
ROOT=Path(__file__).resolve().parents[1]
def offset(q,k): return 17280+(3*(q-1)+k)*STRIDE
def readpart(url,start,count,report):
    for j in range(4):
        try:
            end=start+count-1
            request=Request(url,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'})
            report['requests']+=1
            with urlopen(request,timeout=50) as rr:
                if rr.status!=206 or rr.headers.get('Content-Range','')!=f'bytes {start}-{end}/{EXPECTED}':
                    raise ValueError('Unexpected FITS length or non-exact Range response. No full-file fallback.')
                body=rr.read(count+1)
                report['bytes']+=len(body)
                tag=rr.headers.get('ETag','')
                if report.get('etag') and report['etag']!=tag:raise ValueError('ETag changed')
                if tag:report['etag']=tag
            if len(body)!=count:raise IOError('Short read')
            return body
        except ValueError:raise
        except Exception:
            if j==3:raise
            time.sleep(2**(j+1))
def parse_header(body,k,r):
    h=fits.Header.fromstring(body.decode('ascii'))
    assert h['EXTNAME'].endswith(['.SCI','.RMS','.FLG'][k])
    assert h['BITPIX']==(-32,-32,32)[k] and h['NAXIS1']==NX and h['NAXIS2']==NY
    assert h.get('BSCALE',1)==1 and h.get('BZERO',0)==0
    assert abs((float(r['mid_mjd_utc'])-float(h['MJD-OBS']))*86400-9.64-float(h['EXPTIME'])/2)<0.11
    return h
def fetch(r,opts):
    key='_'.join(r[k] for k in ('target','visit','dither'))
    meta=dict(key=key,requests=0,bytes=0,attempts=[],status='error')
    try:
        assert re.fullmatch(r'P1-\d{3}_\d{5}_[1-4]',key)
        fn=r['vis_file']
        assert re.fullmatch('EUC_VIS_SWL-DET-0'+r['visit']+r'-0'+str(int(r['dither'])-1)+r'-1-0000000__\d{8}T\d{6}\.\d+Z\.fits',fn)
        url='https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/VIS_QUAD/'+r['visit']+'/'+fn
        meta.update(url=url,target=r['target'],visit=r['visit'],dither=r['dither'])
        rd=[float(r[k]) for k in ('approx_ra_deg','approx_dec_deg')]
        path=opts.out/('s'+str(opts.size))/(key+'.npz')
        if not opts.headers_only and path.exists():
            with np.load(path,allow_pickle=False) as obj:
                if str(obj['url'])!=url or not np.allclose(obj['radec'],rd,atol=1e-11,rtol=0):
                    raise ValueError('Cached input mismatch. Use a new output folder.')
                if not np.isin(int(obj['quad']),[int(r[k]) for k in ('guess_quad_1based','alt_quad_1based')]):
                    raise ValueError('Different quadrant in cache')
                if obj['sci'].shape!=obj['flg'].shape or obj['sci'].shape!=obj['rms'].shape:
                    raise IOError('Cache shape mismatch')
                meta.update(status='cached',path=str(path),quad=int(obj['quad']),cx=float(obj['xy'][0]),cy=float(obj['xy'][1]),etag=str(obj['etag']),edge=float(obj['edge']))
                return meta
        best=None
        for field in ('guess_quad_1based','alt_quad_1based'):
            q=int(r[field]);assert 1<=q<=144
            raw=readpart(url,offset(q,0),HS,meta)
            h=parse_header(raw,0,r)
            cx,cy=map(float,WCS(h).all_world2pix(*rd,0))
            edge=min(cx,cy,NX-1-cx,NY-1-cy)
            if not np.isfinite(edge):raise ValueError('Bad WCS')
            meta['attempts'].append([q,round(edge,4)])
            if best is None or edge>best[0]:best=(edge,q,cx,cy,h,raw)
            if edge>5:break
        edge,q,cx,cy,h,raw=best
        meta.update(quad=q,cx=cx,cy=cy,edge=edge)
        if edge<0:meta.update(status='outside_two_guesses');return meta
        if opts.headers_only:meta.update(status='geometry_only');return meta
        # Verify the layout for *all* three HDUs, even for cutouts at edges.
        for k in (1,2):
            e=parse_header(readpart(url,offset(q,k),HS,meta),k,r)
            assert e['EXTNAME'].rsplit('.',1)[0]==h['EXTNAME'].rsplit('.',1)[0]
        rad=opts.size//2
        x,y=round(cx),round(cy)
        lo,hi=max(0,x-rad),min(NX,x+rad+1)
        bottom,top=max(0,y-rad),min(NY,y+rad+1)
        planes={}
        for k,name in enumerate(('sci','rms','flg')):
            b=readpart(url,offset(q,k)+HS+bottom*NX*4,(top-bottom)*NX*4,meta)
            plane=np.frombuffer(b,'>i4' if k==2 else '>f4').reshape(-1,NX)[:,lo:hi]
            planes[name]=plane.astype('i4' if k==2 else 'f4')
        path.parent.mkdir(exist_ok=True,parents=True)
        temp=path.with_suffix('.part.npz')
        np.savez_compressed(temp,**planes,sci_header=raw.decode('ascii'),url=url,etag=meta.get('etag',''),
                radec=rd,xy=[cx,cy],xy0=[lo,bottom],quad=q,edge=edge,mid_mjd=float(r['mid_mjd_utc']))
        os.replace(temp,path)
        meta.update(status='saved',path=str(path))
    except Exception as exc:meta.update(reason=repr(exc))
    return meta

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O, header validation needs assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--plan',type=Path,default=ROOT/'data/plan.csv')
    p.add_argument('--out',type=Path,default=Path('run/cache'))
    g=p.add_mutually_exclusive_group()
    g.add_argument('--targets',nargs='+');g.add_argument('--batch',choices=['A','B','both'])
    g.add_argument('--role',choices=['PILOT','CASE','PRIMARY','EXTENSION'])
    p.add_argument('--size',type=int,choices=[61,121,201,301,601],default=61)
    p.add_argument('--workers',type=int,choices=range(1,9),default=4)
    p.add_argument('--limit',type=int)
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--headers-only',action='store_true')
    a=p.parse_args()
    with open(a.plan) as f:rows=list(csv.DictReader(f))
    wanted=set(a.targets or [])
    if wanted and not wanted.issubset(set(r['target'] for r in rows)):p.error('Unknown target')
    if a.batch:rows=[r for r in rows if a.batch in (r['batch'],'both')]
    elif wanted:rows=[r for r in rows if r['target'] in wanted]
    else:rows=[r for r in rows if r['role']==(a.role or 'PILOT')]
    if a.limit is not None:
        if a.limit<=0:p.error('Set a positive limit')
        rows=rows[:a.limit]
    assert rows and len(set((r['target'],r['vis_file']) for r in rows))==len(rows)
    n=len(rows)
    print(n,'positions, maximum payload without retries (GB):',round(n*(2*HS if a.headers_only else 4*HS+NX*a.size*3*4)/1e9,4))
    if not a.fetch:print('DRY RUN. Use --fetch for network.');p.exit()
    start=time.monotonic();a.out.mkdir(exist_ok=True,parents=True)
    log=a.out/('fetch_'+str(time.time_ns())+'.jsonl')
    total=0;counts=Counter()
    with open(log,'x') as f, ThreadPoolExecutor(a.workers) as pool:
        for i,result in enumerate(pool.map(lambda r:fetch(r,a),rows),1):
            f.write(json.dumps(result)+'\n');f.flush()
            counts[result['status']]+=1;total+=result['bytes']
            if i%50==0 or i==n:print(i,'/',n,round(time.monotonic()-start,1),'s',round(total/1e6,2),'MB',dict(counts),flush=True)
    print('Check log',log)
    if counts['error']:p.exit(2)
