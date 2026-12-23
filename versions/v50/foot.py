"""Radial plantar ink apparatus; shared implicit anatomy, SI units."""
import base as b, network, numpy as np
from PIL import Image
import json, resource
network.repair()
b.P[:]=[p for p in b.P if '.ink ' not in p['name'] and '.digit' not in p['name']]
# Remove distal bone tip only where it would occupy the new central gland.
# Instead place gland below original limb tip, in an expanded plantar pad.
centers=[]; digits=[]
for j in range(7):
 a=j*2*np.pi/7; c=np.array(b.radial(a,2.67,.17)); centers.append(c)
 n=f'radial{j}.foot'; g=c+[0,0,-.055]
 b.ell(n+'.ink gland','gland',g,[.055,.055,.028])
 r=c+[0,0,-.105]; b.chamber(n+'.ink reservoir','ink wall','ink',r,[.045,.045,.024],.005)
 b.hollow(n+'.ink feed','ink wall','ink',g,r,.012,.003)
 end=c+[0,0,-.19]; b.hollow(n+'.ink outlet','ink wall','ink',r,end,.018,.005)
 for k in range(7):
  t=a+2*np.pi*k/7; u=np.array([np.cos(t),np.sin(t),0]); p=c+.10*u; p[2]=.075; q=c+.38*u;q[2]=.047
  digits.append((p,q)); b.tube(n+f'.digit{k}.muscle','muscle',p,q,.030); b.tube(n+f'.digit{k}.tendon','tendon',p+[0,0,.012],q+[0,0,.012],.006)
# Recreate inherited mantle and limbs without old fan-shaped digits.
def envelope(x,y,z):
 rx,ry=b.radii(z); rr=np.sqrt((x/rx)**2+(y/ry)**2); dep=np.where((z>=2.7)&(z<=10.06),(1-rr)*np.minimum(rx,ry),-1.)
 for j,c in enumerate(centers):
  a=j*2*np.pi/7
  def lp(t):return b.radial(a,.32+2.35*t,2.78*(1-t)**.85+.17*t)
  for k in range(12):
   t=k/12;dep=np.maximum(dep,.24-.12*t-b.segment_distance(x,y,z,lp(t),lp((k+1)/12)))
  rr=np.sqrt(((x-c[0])/.16)**2+((y-c[1])/.16)**2+((z-.085)/.085)**2);dep=np.maximum(dep,(1-rr)*.085)
 for p,q in digits:dep=np.maximum(dep,.046-b.segment_distance(x,y,z,p,q))
 return dep
b.envelope=envelope
import engine as e
# Rebuild even if engine was imported before anatomy was modified.
import importlib
e=importlib.reload(e)
def sample(x,y,z):
 x,y,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float),np.asarray(z,float));out=e.sample(x,y,z);dep=envelope(x,y,z)
 for c in centers:
  d=b.segment_distance(x,y,z,c+[0,0,-.105],c+[0,0,-.19]);mask=(dep>=0)&(d<=.018)&(z<=.065);out=np.where(mask,b.I['ink wall'],out);out=np.where(mask&(d<=.013),b.I['ink'],out)
 return out

def verify():
 checks=[]
 for c in centers:
  z=np.linspace(-.025,.065,91);a=np.arange(8)*np.pi/4; offsets=np.vstack(([0,0],np.column_stack((.010*np.cos(a),.010*np.sin(a)))));p=np.array([[c[0]+dx,c[1]+dy,h] for h in z for dx,dy in offsets]);inside=envelope(*p.T)>=0;v=sample(*p.T);checks.append({'internal':int(inside.sum()),'bad':int(np.count_nonzero(v[inside]!=b.I['ink'])),'external_bad':int(np.count_nonzero(v[~inside]!=0))})
 return checks
if __name__=='__main__':
 checks=verify(); c=centers[0];u=np.linspace(-.43,.43,480);x,y=np.meshgrid(c[0]+u,c[1]+u[::-1]);rgb=np.array([tuple(bytes.fromhex(m['color'][1:])) for m in b.M],np.uint8)
 for name,z in [('sole',.045),('gland',.115)]:
  arr=np.concatenate([sample(x[k:k+16],y[k:k+16],z) for k in range(0,480,16)]);Image.fromarray(rgb[arr]).save(name+'.png')
 report={'feet':7,'digits':49,'outlet_checks':checks,'peak_rss_mib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024};print(report);json.dump(report,open('report.json','w'),indent=2)
