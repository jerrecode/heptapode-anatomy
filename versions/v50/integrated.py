"""Unified material query for inherited body and active terminal digits.
Contact is a conservative kinematic constraint, not a force solver.
"""
import numpy as np, json, resource
import plantar as p, digits as d, active_digits as a
from PIL import Image
b=p.b
# Remove obsolete digit primitives and capsule envelopes from the inherited model.
b.P[:]=[v for v in b.P if '.digit' not in v['name']]
p.h.f.digits.clear()
import importlib
p.h.f.e=importlib.reload(p.h.f.e)
MAP=np.array([0,b.I['muscle'],b.I['muscle'],b.I['fascia'],b.I['dermis'],b.I['fat'],b.I['skin'],b.I['tendon']],np.uint8)
class Organism:
 def __init__(self,activation=(.28,.60,.54,.07,0),ground=0.):
  self.instances=[]
  for j in range(7):
   for k in range(7):
    angle=2*np.pi*(j+k)/7; e=np.array([np.cos(angle),np.sin(angle),0]); f=np.array([-e[1],e[0],0]); origin=np.array(p.h.f.centers[j]);origin[2]=.075;origin+=.10*e
    r=a.solve(*activation); kw={key:r[key] for key in ('stretch','bend','twist')}
    # Conservative lower bound: full proximal radius at every axial station.
    lower=origin[2]+min(0,kw['bend'])-d.R/np.sqrt(kw['stretch'])
    if lower<ground: raise ValueError('pose violates conservative ground clearance')
    self.instances.append((origin,e,f,kw,lower))
 def sample(self,x,y,z):
  x,y,z=np.broadcast_arrays(x,y,z);shape=x.shape; xyz=np.column_stack([v.ravel() for v in (x,y,z)]);out=p.sample(x,y,z).ravel(); hits=np.zeros(len(out),np.uint8)
  for o,e,f,kw,_ in self.instances:
   delta=xyz-o; ids=np.flatnonzero(np.max(abs(delta),axis=1)<.55)
   if not len(ids):continue
   v=delta[ids]; local=np.column_stack((v@e,v@f,v[:,2])); m=d.material(d.inverse(local,**kw)); idx=ids[m>0];hits[idx]+=1
   # Preserve inherited anatomy in attachment overlap; digits extend exterior only.
   free=out[idx]==0;out[idx[free]]=MAP[m[m>0][free]]
  return out.reshape(shape),hits.reshape(shape)
 def section(self,path,z=.075,n=512):
  c=p.h.f.centers[0];u=np.linspace(-.48,.48,n);rgb=np.array([tuple(bytes.fromhex(m['color'][1:])) for m in b.M],np.uint8);img=Image.new('RGB',(n,n));overlap=0
  for i in range(0,n,16):
   x,y=np.meshgrid(c[0]+u,c[1]+u[::-1][i:i+16]);v,h=self.sample(x,y,z);overlap+=int((h>1).sum());img.paste(Image.fromarray(rgb[v]),(0,i))
  img.save(path);return overlap
if __name__=='__main__':
 rest=Organism((0,0,0,0,0));active=Organism();overlaps=[rest.section('rest_sole.png'),active.section('active_sole.png')];assert len(active.instances)==49
 # Test points on each digit centerline, including distal tips.
 pts=[]
 for o,e,f,kw,_ in active.instances:
  q=d.deform(np.column_stack((np.linspace(.01,.27,20),np.zeros((20,2)))),**kw);pts.extend(o+q[:,0,None]*e+q[:,1,None]*f+q[:,2,None]*[0,0,1])
 v,h=active.sample(*np.array(pts).T);assert np.all(v>0) and np.all(h>=1)
 try:Organism(ground=.2);raise AssertionError('ground rejection failed')
 except ValueError:pass
 report=dict(instances=49,centerline_points=len(v),unoccupied=int((v==0).sum()),multiple_digit_centerline_hits=int((h>1).sum()),section_overlap_pixels=overlaps,minimum_conservative_clearance_mm=min(t[-1] for t in active.instances)*1000,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,activation=[.28,.60,.54,.07,0]);json.dump(report,open('integration_report.json','w'),indent=2);print(report)
