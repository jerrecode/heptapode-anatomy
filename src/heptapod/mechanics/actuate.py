"""Local sagittal joint dynamics with antagonistic tensile actuators, SI units."""
import numpy as np
from heptapod.anatomy.joints import scale
from heptapod.anatomy.routing33 import center
# Joint at 2/24, close to the last inspected position.
t0=2/24;s=float(scale(t0));r=.29*s;I=12.;K=18000*s**3;D=900*s**3;limit=.12;cap=4269.654656*s**3/r
# Series elastic muscle-tendon actuator: shortening generates tension, never compression.
k=cap/.035

def torque(q,a,b):
 f=np.clip(k*np.array([.035*a-r*q,.035*b+r*q]),0,cap)
 return r*(f[0]-f[1]),f

def run(a=.7,b=.15,external=0,dt=.0005,duration=2):
 if not (0<=a<=1 and 0<=b<=1 and 0<dt<=.001 and duration>0):raise ValueError('invalid input')
 q=w=0.;trace=[]
 for i in range(round(duration/dt)):
  t=i*dt; ramp=min(1,t/.25);m,f=torque(q,a*ramp,b*ramp);w+=dt*(m-K*q-D*w+external)/I;q+=dt*w
  if abs(q)>limit:q=np.clip(q,-limit,limit);w=0.
  if i%max(1,round(.01/dt))==0:trace.append([t,q,w,*f])
 return q,np.array(trace)
# Smooth localized bending map: rigid rotation distal to joint, gradual rotation through cartilage.
def deform(t,u,v,q):
 from heptapod.anatomy.joints import sweep
 t=np.asarray(t);p=sweep(t,u,v);o=center(t0);h=np.clip((t-t0+.005)/.01,0,1);ang=q*h*h*(3-2*h);d=p-o;c=np.cos(ang);sn=np.sin(ang);return o+np.stack((c*d[...,0]-sn*d[...,2],d[...,1],sn*d[...,0]+c*d[...,2]),axis=-1)
