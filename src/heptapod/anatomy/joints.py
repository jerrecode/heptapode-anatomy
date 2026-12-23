"""Procedural swept joint domains, inverse map and continuous service lumens."""
import numpy as np
from heptapod.anatomy.taper import design
from heptapod.anatomy.routing33 import center,frame
from heptapod.anatomy.tendon_opt import material
T,S,_=design()
P=(.075,.29,.065)
def scale(t):return np.interp(t,T,S)
def sweep(t,u,v):
 t,u,v=np.broadcast_arrays(t,u,v);return center(t)+scale(t)[...,None]*(u[...,None]*np.array([0,1,0])+v[...,None]*frame(t))
def inverse(x):
 x=np.asarray(x);lo=np.zeros(x.shape[:-1]);hi=np.ones_like(lo)
 for _ in range(40):
  t=(lo+hi)/2;c=center(t); tangent=np.stack((np.full_like(t,2.35),np.zeros_like(t),-5.22*(1-t)),axis=-1);f=np.sum((x-c)*tangent,axis=-1);lo=np.where(f>0,t,lo);hi=np.where(f>0,hi,t)
 t=(lo+hi)/2;d=x-center(t);return t,d[...,1]/scale(t),np.sum(d*frame(t),axis=-1)/scale(t)
def labels(t,u,v):
 t,u,v=np.broadcast_arrays(t,u,v);m=material(u,v,P);phase=(t*24)%1; joint=(phase<.12)|(phase>.88);m[joint&((m==3)|(m==4))]=8
 # service channels: explicit wall and lumen, separated from tendon domains
 for sign in [-1,1]:
  q=np.hypot(u-sign*.225,v);m[q<.022]=9;m[q<.014]=10 if sign==1 else 11
 # cartilage guide rings around tendon sheaths at joint stations
 for a in [-1,1]:
  for b in [-1,1]:
   q=np.hypot(u-a*.075,v-b*.29);m[joint&(q>=.065)&(q<.073)]=8
 return np.where((t>=0)&(t<=1),m,0)
