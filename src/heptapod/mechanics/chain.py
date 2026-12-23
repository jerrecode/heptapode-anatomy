"""Seven planar joint chains, shared series-elastic tendon pairs. SI units."""
import numpy as np
from heptapod.anatomy.joints import scale
from heptapod.anatomy.routing33 import center
T=np.arange(1,24)/24; S=scale(T); R=.29*S; K=18000*S**3; D=900*S**3; I=12*S**3
# One continuous antagonistic tendon pair per limb; distal narrowest section limits tension.
CAP=float(2*np.pi*(.065*scale(1))**2*20e6); FCAP=min(CAP,4269.654656/.29); SHORT=.035; KT=FCAP/SHORT

def forces(q,a,b):
 d=q@R
 return np.clip(KT*(SHORT*a-d),0,FCAP),np.clip(KT*(SHORT*b+d),0,FCAP)

def run(a=.54,b=1.,external=-3000.,dt=.0005,duration=2.):
 a,b,external=[np.broadcast_to(np.asarray(x,float),(7,)) for x in (a,b,external)]
 if not all(np.isfinite(x).all() for x in (a,b,external)) or np.any((a<0)|(a>1)|(b<0)|(b>1)) or not 0<dt<=.001 or not 0<duration<=20:raise ValueError('invalid inputs')
 q=np.zeros((7,23));w=q.copy();trace=[];m=np.zeros_like(q);m[:,1]=external
 for j in range(round(duration/dt)):
  ramp=min(1,j*dt/.25);fa,fb=forces(q,a*ramp,b*ramp);w+=dt*((fa-fb)[:,None]*R-K*q-D*w+m*ramp)/I;q+=dt*w
  hit=abs(q)>.12;q=np.clip(q,-.12,.12);w[hit]=0
  if j%max(1,round(.01/dt))==0:trace.append(q.copy())
 return q,np.array(trace)

def skeleton(q):
 # Rest chord lengths retained by serial forward kinematics.
 p=center(np.linspace(0,1,25));d=np.diff(p,axis=0);ang=np.concatenate([np.zeros((7,1)),np.cumsum(q,axis=1)],axis=1);c=np.cos(ang);s=np.sin(ang);dx=c*d[:,0]-s*d[:,2];dz=s*d[:,0]+c*d[:,2];local=np.concatenate([np.broadcast_to(p[0],(7,1,3)),p[0]+np.cumsum(np.stack([dx,np.zeros_like(dx),dz],axis=-1),axis=1)],axis=1);a=np.arange(7)*2*np.pi/7;return local*np.cos(a)[:,None,None]*np.array([1,0,0])+local*np.sin(a)[:,None,None]*np.array([0,1,0])+local*np.array([0,0,1]) if False else np.stack([local[:,:,0]*np.cos(a)[:,None],local[:,:,0]*np.sin(a)[:,None],local[:,:,2]],axis=-1)
