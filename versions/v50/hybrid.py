"""V20 hybrid ink hypothesis; SI geometry, reduced-order volume model."""
import numpy as np
import json, resource
from pathlib import Path
from PIL import Image
import foot as f
b=f.b
# Retain local reservoir and plantar outlet; replace local pigment gland with modifier.
# Build before reloading the spatial index.
b.P[:]=[p for p in b.P if '.ink feed' not in p['name']]
STORAGE=(.225,.04,2.965); STORAGE_RADII=(.08,.08,.105); STORAGE_WALL=.012
GLAND=(.225,.04,3.125)
b.ell('central pigment gland','gland',GLAND,(.04,.04,.04))
b.chamber('central ink storage','ink wall','ink',STORAGE,STORAGE_RADII,STORAGE_WALL)
CENTRAL_ROUTES=json.loads(Path(__file__).with_name('central_routes.json').read_text())
paths=[]; walls=[]; lumens=[]
def duct(name,p,q,r=.009,w=.003):
 b.hollow(name,'ink wall','ink',p,q,r,w);walls.append(b.P[-2]);lumens.append(b.P[-1])
duct('central ink collecting duct',GLAND,STORAGE)
for j,c in enumerate(f.centers):
 a=j*2*np.pi/7
 points=[np.array(p) for p in CENTRAL_ROUTES[j]]
 points.append(points[-1]+np.array(b.radial(a+np.pi/2,.105,0)))
 for t in np.linspace(0,1,25):
  p=np.array(b.radial(a,.32+2.35*t,2.78*(1-t)**.85+.17*t));p+=np.array(b.radial(a+np.pi/2,.105*(1-.45*t),0));points.append(p)
 points.append(c+[0,0,-.105]);paths.append(np.array(points))
 for k,(p,q) in enumerate(zip(points,points[1:])):duct(f'radial{j}.ink supply{k}',p,q)
# Union walls then lumens so adjacent segments cannot obstruct each other.
ids={id(p) for p in walls+lumens};b.P[:]=[p for p in b.P if id(p) not in ids]+walls+lumens
import importlib
f.e=importlib.reload(f.e)
sample=f.sample

def simulate(dt=.001,duration=12):
 if not 0<dt<=.01 or duration<=0:raise ValueError('invalid integration settings')
 # Volumes in mL, pressure kPa. Central pump replenishes at bounded rate.
 central=200.;local=np.full(7,40.); emitted=np.zeros(7); produced=0.;trace=[]
 for k in range(round(duration/dt)):
  t=k*dt; prod=min(2*dt,300-central);central+=prod;produced+=prod
  active=(np.arange(7)*.7+1<=t)&(t<np.arange(7)*.7+1.5)
  refill=np.where(active,0,np.minimum(3*dt,60-local));refill*=min(1,central/max(refill.sum(),1e-30));central=max(0.,central-refill.sum());local+=refill
  discharge=np.where(active,np.minimum(50*dt,local),0);local-=discharge;emitted+=discharge
  if k%100==0:trace.append([t,central,*local,*emitted])
 return dict(initial_ml=480,produced_ml=produced,central_ml=central,local_ml=local.tolist(),emitted_ml=emitted.tolist(),balance_error_ml=float(480+produced-central-local.sum()-emitted.sum()),trace=trace)
if __name__=='__main__':
 checks=[]
 for path in paths:
  pts=np.concatenate([np.linspace(p,q,9) for p,q in zip(path,path[1:])]);v=sample(*pts.T);blocked=np.zeros(len(pts),bool)
  for obj in b.P:
   if 'ink' in obj['name'] or obj['mat'] not in [b.I[n] for n in ('bone','cartilage','marrow','digestive wall','digestive contents','nerve','blood','hydraulic fluid')]:continue
   if obj['kind']=='ell': hit=np.sum(((pts-np.array(obj['c']))/obj['r'])**2,axis=1)<=1
   else:hit=b.segment_distance(*pts.T,obj['a'],obj['b'])<=obj['r']
   blocked|=hit
  checks.append(dict(samples=len(v),ink=int((v==b.I['ink']).sum()),outside=int((v==0).sum()),raw_protected_conflicts=int(blocked.sum())))
 sim=simulate();assert abs(sim['balance_error_ml'])<1e-7;assert min(sim['local_ml'])>=0
 report=dict(supply_checks=checks,plantar_checks=f.verify(),simulation={k:v for k,v in sim.items() if k!='trace'},peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 json.dump(report,open('report.json','w'),indent=2);json.dump(sim['trace'],open('trace.json','w'));print(report)
