"""Procedural anatomy prototype. Coordinates in metres; labels are exclusive."""
import numpy as np
import json, math
from pathlib import Path
M=[]; P=[]
def material(name,color,rho,E,nu=.45):
 M.append(dict(name=name,color=color,density=rho,young_pa=E,poisson=nu)); return len(M)-1
outside=material('outside','#10151c',0,0)
for n,c,r,e in [('connective','#aaa18e',1050,2e5),('skin','#82776b',1100,2e6),('dermis','#b99b87',1100,1e6),('fat','#d8b568',920,1e4),('fascia','#d1c9b8',1100,5e6),('muscle','#a94e55',1060,8e4),('tendon','#eee0bb',1120,5e8),('bone','#e0cba5',1800,1e10),('cartilage','#79b5bb',1100,2e6),('marrow','#a66c61',1050,2e4),('arterial wall','#b94761',1100,2e5),('venous wall','#527eae',1100,1e5),('blood','#e45b65',1050,0),('hydraulic wall','#318c84',1100,3e5),('hydraulic fluid','#48aaa1',1050,0),('airway wall','#65abc6',1050,2e5),('gas','#253b50',3,0),('exchange tissue','#8fc4cf',1050,3e4),('mucosa','#d38f9b',1050,2e4),('vocal membrane','#a28ac8',1050,4e4),('nerve','#d9bc53',1040,3e4),('brain','#e6ce81',1040,5e3),('digestive wall','#91aa60',1050,5e4),('digestive contents','#586b3d',1050,0),('gland','#cf996d',1050,3e4),('ink','#40314d',1100,0),('ink wall','#71617e',1050,8e4),('reproductive','#b681a1',1050,3e4),('excretory','#78b9bd',1050,4e4),('urine','#b5d6a0',1030,0),('lens','#c0e8ee',1100,1e5),('retina','#e1a15e',1050,2e4),('sensory fluid','#80aebf',1050,0),('valve leaflet','#e8a9b0',1100,2e5),('immune','#b1c69b',1050,3e4),('joint fluid','#a0d4dd',1050,0),('elastic membrane','#c8a9d8',1050,1e5),('pigment epithelium','#574c4b',1100,1e5)]: material(n,c,r,e)
I={m['name']:i for i,m in enumerate(M)}
def add(name,kind,mat,**kw): P.append(dict(name=name,kind=kind,mat=I[mat],**kw))
def ell(n,m,c,r): add(n,'ell',m,c=list(c),r=list(r))
def tube(n,m,a,b,r): add(n,'tube',m,a=list(a),b=list(b),r=r)
def hollow(n,m,l,a,b,r,wall): tube(n+'.wall',m,a,b,r);tube(n+'.lumen',l,a,b,r-wall)
def chamber(n,m,l,c,r,wall): ell(n+'.wall',m,c,r);ell(n+'.lumen',l,c,[v-wall for v in r])
def radial(a,r,z):return (r*math.cos(a),r*math.sin(a),z)
Z=[2.7,3.1,4,5,6,7,8,8.7,9.3,9.8,10.06]; RX=[.48,.5,.65,1,1.35,1.55,1.48,1.1,.55,.3,.001]; RY=[.36,.38,.48,.65,.83,.975,.94,.75,.45,.25,.001]
def radii(z):return np.interp(z,Z,RX),np.interp(z,Z,RY)
# Peripheral territories. Each repeated structure is instantiated from a template.
for j in range(7):
 a=j*2*math.pi/7; b=a+math.pi/7; n=f'radial{j}'
 for k in range(18):
  z=3.0+k*.31; rx,ry=radii(z); c=(float(rx)*.78*math.cos(a),float(ry)*.78*math.sin(a),z)
  ell(f'{n}.ossicle{k}','bone',c,(.045,.045,.125));ell(f'{n}.marrow{k}','marrow',c,(.022,.022,.09));ell(f'{n}.disc{k}','cartilage',(c[0],c[1],z+.145),(.047,.047,.025))
  if k<17:
   zz=z+.31; xx,yy=radii(zz); d=(float(xx)*.78*math.cos(a),float(yy)*.78*math.sin(a),zz)
   for s in [-1,1]:
    off=np.array(radial(a+math.pi/2,s*.065,0));tube(f'{n}.muscle{k}.{s}','muscle',np.array(c)+off,np.array(d)+off,.035);tube(f'{n}.tendon{k}.{s}','tendon',np.array(c)+off*.6,np.array(d)+off*.6,.012)
 for k in range(4):
  z=5.8+k*.65; rx,ry=radii(z); c=(float(rx)*.53*math.cos(a),float(ry)*.53*math.sin(a),z)
  ell(f'{n}.exchange{k}','exchange tissue',c,(.14,.12,.27))
  for h in range(5):
   x,y,zz=c; hollow(f'{n}.aircap{k}.{h}','airway wall','gas',(x+(h-2)*.035,y,zz-.19),(x+(h-2)*.035,y,zz+.19),.013,.003)
   tube(f'{n}.bloodcap{k}.{h}','blood',(x+(h-2)*.035+.015,y+.025,zz-.19),(x+(h-2)*.035+.015,y+.025,zz+.19),.005)
 for k in range(13):
  z=3.2+k*.43; zz=z+.43; rx,ry=radii(z); xx,yy=radii(zz)
  for typ,wall,lumen,ang,rr in [('artery','arterial wall','blood',a-.15,.025),('vein','venous wall','blood',a+.15,.028),('hydraulic','hydraulic wall','hydraulic fluid',a+.28,.019),('airway','airway wall','gas',a,.032)]:
   f=.62 if typ!='airway' else .40
   hollow(f'{n}.{typ}{k}',wall,lumen,(float(rx)*f*math.cos(ang),float(ry)*f*math.sin(ang),z),(float(xx)*f*math.cos(ang),float(yy)*f*math.sin(ang),zz),rr,.006)
  tube(f'{n}.nerve{k}','nerve',(float(rx)*.7*math.cos(b),float(ry)*.7*math.sin(b),z),(float(xx)*.7*math.cos(b),float(yy)*.7*math.sin(b),zz),.016)
 for name,mat,z,r,rr in [('digestive gland','gland',4.5,.43,(.11,.09,.23)),('gonad','reproductive',4.1,.36,(.075,.07,.17)),('filter','excretory',3.75,.28,(.07,.06,.12)),('immune','immune',4.9,.45,(.06,.06,.1)),('endocrine','gland',5.2,.43,(.05,.05,.08))]:ell(f'{n}.{name}',mat,radial(b,r,z),rr)
 chamber(f'{n}.pump','muscle','blood',radial(a,.36,5.25),(.12,.09,.19),.025)
 chamber(f'{n}.bellows','muscle','gas',radial(a,.46,5.05),(.12,.09,.16),.018)
 chamber(f'{n}.ink reservoir','ink wall','ink',radial(a,.22,3.35),(.065,.065,.13),.012)
 ell(f'{n}.ink gland','gland',radial(b,.22,3.55),(.055,.055,.10))
 hollow(f'{n}.ink duct','ink wall','ink',radial(a,.22,3.25),radial(a,.40,2.77),.022,.006)
 hollow(f'{n}.ureter','excretory','urine',radial(b,.28,3.75),radial(b,.34,2.83),.016,.004)
 # Sensory crown: optical, auditory, chemical and thermal receptors.
 c=radial(a,.22,9.35);ell(f'{n}.eye','pigment epithelium',c,(.055,.055,.07));ell(f'{n}.lens','lens',radial(a,.25,9.35),(.035,.035,.045));ell(f'{n}.retina','retina',radial(a,.19,9.35),(.02,.035,.045))
 chamber(f'{n}.ear','elastic membrane','sensory fluid',radial(b,.17,9.15),(.05,.05,.09),.009);ell(f'{n}.auditory hammer','bone',radial(b,.17,9.15),(.012,.012,.035))
 for k,typ in enumerate(['olfactory','taste','pheromone','infrared']):ell(f'{n}.{typ}','retina',radial(a,.26,9.45+k*.075),(.018,.018,.025))
 # Limb centerline and articulated elements.
 def lp(t):return np.array(radial(a,.32+2.35*t,2.78*(1-t)**.85+.17*t))
 for k in range(24):
  t=k/24; u=(k+1)/24; p,q=lp(t),lp(u); r=.24-.12*t
  tube(f'{n}.limb{k}.bone','bone',p,q-(q-p)*.16,r*.30);tube(f'{n}.limb{k}.marrow','marrow',p+(q-p)*.1,q-(q-p)*.24,r*.13);tube(f'{n}.limb{k}.cartilage','cartilage',q-(q-p)*.16,q,r*.32)
  for s in [-1,1]:
   off=np.array(radial(a+math.pi/2,s*r*.56,0));tube(f'{n}.limb{k}.muscle{s}','muscle',p+off,q+off,r*.19);tube(f'{n}.limb{k}.ligament{s}','tendon',p+off*.65,q+off*.65,r*.055)
  for typ,mat,l,off in [('artery','arterial wall','blood',.34),('vein','venous wall','blood',-.34),('hydraulic','hydraulic wall','hydraulic fluid',.42)]:
   o=np.array(radial(a+math.pi/2,r*off,0))+[0,0,r*.35];hollow(f'{n}.limb{k}.{typ}',mat,l,p+o,q+o,r*.065,r*.02)
  tube(f'{n}.limb{k}.nerve','nerve',p+[0,0,-r*.45],q+[0,0,-r*.45],r*.055)
 for d in range(7):
  p=lp(1);q=p+np.array(radial(a+(d-3)*.22,.34,0));q[2]=.08
  tube(f'{n}.digit{d}.muscle','muscle',p,q,.032);tube(f'{n}.digit{d}.tendon','tendon',p,q,.008)
# Axial organs: separate axial acoustic and alimentary routes.
ell('cognitive core','brain',(0,0,9.25),(.18,.15,.37));tube('axial nerve','nerve',(0,-.12,3),(0,-.12,9.1),.027)
chamber('stomach','digestive wall','digestive contents',(0,0,4.35),(.24,.18,.46),.035)
hollow('feeding esophagus','digestive wall','digestive contents',(0,0,2.7),(0,0,3.95),.11,.025)
for k in range(5):
 p=(.15*math.sin(k*1.6),-.16,4.6+k*.17);q=(.15*math.sin((k+1)*1.6),-.16,4.6+(k+1)*.17);hollow(f'intestine{k}','digestive wall','digestive contents',p,q,.055,.012)
chamber('vocal pressure sac','muscle','gas',(0,.05,5.65),(.25,.20,.27),.035)
hollow('axial acoustic duct','airway wall','gas',(0,.05,5.8),(0,.05,9.85),.095,.018)
for k in range(5):
 z=6.2+k*.55;chamber(f'resonator{k}','elastic membrane','gas',(0,.06,z),(.20,.17,.19),.025)
for k in range(3):
 z=5.98+k*.23
 for s in [-1,1]:
  ell(f'oscillator{k}.{s}','vocal membrane',(s*.065,.05,z),(.045,.065,.025));ell(f'tensioner{k}.{s}','muscle',(s*.14,.05,z),(.05,.055,.07));tube(f'tension tendon{k}.{s}','tendon',(s*.07,.05,z),(s*.14,.05,z),.012);ell(f'swell{k}.{s}','hydraulic fluid',(s*.11,.10,z),(.023,.025,.04))
 ell(f'valve{k}','valve leaflet',(0,.05,z-.07),(.055,.06,.009))
# Construct each continuous conduit as union of its segment walls, then union of lumens.
# Group by named anatomical pathway, never by fluid alone.
import re
from collections import defaultdict
_groups=defaultdict(list)
for _p in P:
 if _p['kind']=='tube' and _p['name'].endswith(('.wall','.lumen')):
  _key=re.sub(r'(?<=limb)\d+','',_p['name'].rsplit('.',1)[0])
  _key=re.sub(r'(artery|vein|hydraulic|airway|intestine)\d+$',r'\1',_key)
  _groups[_key].append(_p)
_order={id(p):i for i,p in enumerate(P)}
for _g in _groups.values():
 _slots=sorted(_order[id(p)] for p in _g)
 _sorted=sorted(_g,key=lambda p:p['name'].endswith('.lumen'))
 for _i,_p in zip(_slots,_sorted):P[_i]=_p
# Continuous body envelope: mantle, seven appendages and digits.
def segment_distance(x,y,z,a,b):
 a=np.asarray(a);b=np.asarray(b);d=b-a;t=np.clip(((x-a[0])*d[0]+(y-a[1])*d[1]+(z-a[2])*d[2])/np.dot(d,d),0,1);return np.sqrt((x-a[0]-t*d[0])**2+(y-a[1]-t*d[1])**2+(z-a[2]-t*d[2])**2)
def envelope(x,y,z):
 rx,ry=radii(z); rr=np.sqrt((x/rx)**2+(y/ry)**2); depth=np.where((z>=2.7)&(z<=10.06),(1-rr)*np.minimum(rx,ry),-1.)
 for j in range(7):
  a=j*2*math.pi/7
  def lp(t):return radial(a,.32+2.35*t,2.78*(1-t)**.85+.17*t)
  for k in range(12):
   t=k/12;depth=np.maximum(depth,.24-.12*t-segment_distance(x,y,z,lp(t),lp((k+1)/12)))
  for d in range(7):
   p=np.array(lp(1));q=p+np.array(radial(a+(d-3)*.22,.34,0));q[2]=.08;depth=np.maximum(depth,.043-segment_distance(x,y,z,p,q))
 return depth
# One authoritative material query. Priority is explicit; clipping is not proof of valid organ packing.
def sample(x,y,z):
 x,y,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float),np.asarray(z,float));dep=envelope(x,y,z);out=np.full(x.shape,I['connective'],np.uint8)
 for p in P:
  if p['kind']=='ell':
   a=p['c'];r=p['r'];mask=((x-a[0])/r[0])**2+((y-a[1])/r[1])**2+((z-a[2])/r[2])**2<=1
  else:
   a=p['a'];b=p['b'];r=p['r'];mask=segment_distance(x,y,z,a,b)<=r
  out[mask]=p['mat']
 # Skin layers take precedence over organs, with thinner appendage skin.
 s=np.where(z<2.7,.45,1.);out[dep<.045*s]=I['fascia'];out[dep<.035*s]=I['fat'];out[dep<.014*s]=I['dermis'];out[dep<.004*s]=I['skin'];out[dep<0]=0
 return out

def slice_image(axis='y',at=0,n=512):
 from PIL import Image
 if not 16<=n<=2048:raise ValueError('resolution must be 16..2048')
 if axis not in 'xyz' or len(axis)!=1:raise ValueError('axis')
 u=np.linspace(-3.2,3.2,n);v=np.linspace(10.1,-.1,n) if axis!='z' else u[::-1];x,y=np.meshgrid(u,v); args=(x,at,y) if axis=='y' else (at,x,y) if axis=='x' else (x,y,at)
 # bounded tiles, no dense 3D allocation
 result=np.empty((n,n),np.uint8)
 for k in range(0,n,16):result[k:k+16]=sample(*(a[k:k+16] if isinstance(a,np.ndarray) else a for a in args))
 rgb=np.array([tuple(bytes.fromhex(m['color'][1:])) for m in M],np.uint8);return Image.fromarray(rgb[result])
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--axis',default='y');ap.add_argument('--at',type=float,default=0);ap.add_argument('--resolution',type=int,default=256);ap.add_argument('--output',default='slice.png');args=ap.parse_args();slice_image(args.axis,args.at,args.resolution).save(args.output)
