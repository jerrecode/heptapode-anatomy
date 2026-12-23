"""Conduit junction repair and sampled cross-sectional audit."""
import base as b
import numpy as np,re,json
from collections import defaultdict

def groups():
 g=defaultdict(list)
 for p in b.P:
  m=re.fullmatch(r'(radial\d+)\.limb(\d+)\.(artery|vein|hydraulic)\.lumen',p['name'])
  if m:g[m[1],m[3]].append((int(m[2]),p))
 return [sorted(v) for v in g.values()]
def gaps():
 return [float(np.linalg.norm(np.array(p['b'])-q['a'])) for g in groups() for (_,p),(_,q) in zip(g,g[1:])]
def repair():
 byname={p['name']:p for p in b.P}
 for g in groups():
  for (_,p),(_,q) in zip(g,g[1:]):
   mid=((np.array(p['b'])+q['a'])/2).tolist()
   for item,end in [(p,'b'),(q,'a')]:
    item[end]=mid.copy();byname[item['name'].replace('.lumen','.wall')][end]=mid.copy()
def cross_audit(e,details=False):
 rows=[]
 for p in e.P:
  if p['kind']!='tube' or not p['name'].endswith('.lumen'):continue
  a=np.array(p['a']);d=np.array(p['b'])-a;u=d/np.linalg.norm(d);v=np.cross(u,[0,0,1] if abs(u[2])<.9 else [1,0,0]);v/=np.linalg.norm(v);w=np.cross(u,v)
  pts=np.array([a+t*d+off for t in [.1,.3,.5,.7,.9] for off in [np.zeros(3)]+[p['r']*.8*(np.cos(k*np.pi/4)*v+np.sin(k*np.pi/4)*w) for k in range(8)]])
  rows.append((p,pts))
 vals=e.sample(*np.concatenate([x[1] for x in rows]).T).reshape(-1,45)
 result={'tubes':len(rows),'samples':int(vals.size),'bad_samples':int(sum(np.count_nonzero(v!=p['mat']) for (p,_),v in zip(rows,vals))),'affected_tubes':int(sum(np.any(v!=p['mat']) for (p,_),v in zip(rows,vals)))}
 if details:
  counts=defaultdict(lambda:dict(tubes=0,samples=0,bad_samples=0,affected_tubes=0))
  affected=[]
  for (p,_),v in zip(rows,vals):
   mat=b.M[p['mat']]['name'];r=counts[mat];n=int(np.count_nonzero(v!=p['mat']));r['tubes']+=1;r['samples']+=len(v);r['bad_samples']+=n;r['affected_tubes']+=int(n>0)
   if n:
    bad=v[v!=p['mat']];labels,num=np.unique(bad,return_counts=True)
    affected.append(dict(name=p['name'],expected=mat,bad_samples=n,actual={b.M[int(a)]['name']:int(k) for a,k in zip(labels,num)}))
  result.update(by_fluid=dict(counts),affected=affected)
 return result
