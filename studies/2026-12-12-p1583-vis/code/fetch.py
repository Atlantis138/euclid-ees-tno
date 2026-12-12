from get import *
base=np.array(list(pool.map(head,[('66335_0L',i) for i in range(144)])))
tri=[0,21,143]
print(base[tri],flush=True)
mat=np.c_[base,np.ones(144)]@np.linalg.inv(np.c_[base[tri],np.ones(3)])
def job(k):
 try:
  pos=rows[k]['pos']
  d=np.linalg.norm((mat@np.array([head((k,i)) for i in tri])-pos)*[.995,1],axis=1)
  out=[]
  for i in np.argsort(d)[:5]:
   if d[i]>max(.05,d.min()+.001):break
   h=fits.Header.fromstring(read(k,3*i).decode())
   x,y=map(float,WCS(h).all_world2pix(*pos,0))
   m=min(x,y,2047-x,2065-y)
   out.append((m,int(i),x,y,h['EXTNAME']))
  m,i,x,y,e=max(out)
  if m>=-3:
   a=max(0,int(y)-60);n=min(2066,int(y)+61)-a
   ar=[np.frombuffer(read(k,3*i+j,8640+a*8192,n*8192),'>i4' if j==2 else '>f4').reshape(n,2048) for j in range(3)]
   np.savez(W/(k+'.npz'),ar=ar,x=x,y=y-a)
  print(k,round(m,1),e,flush=True)
  return k,[m,i,x,y,e]
 except Exception as ex:
  print(k,repr(ex),flush=True);return k,str(ex)
if 'control' in sys.argv:
 sel={}
 for t in json.load(open(A/'single_phase1.json'))['tracks']:
  if t['name'] not in ('P1-570','P1-592'):continue
  for q in t['points']:
   if q.get('used') and q['obs']=='66335':
    k=next(k for k,v in rows.items() if q['file'] in v['url'])
    a=t['name']+k;sel[a]=rows[a]=dict(rows[k],pos=[q['ra'],q['dec']])
 json.dump(sel,open('results/control.json','w'))
 out=dict(pool.map(job,sel));name='controls'
else:
 out=dict(pool.map(job,sorted(rows,key=lambda k:not rows[k]['inside'])));name='loc'
json.dump(out,open('results/'+name+'.json','w'),indent=1)
