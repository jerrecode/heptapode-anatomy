"""Explicit disjoint proximal cross-section; SI units. Local design, not body integration."""
import numpy as np
# Two opposing annular sectors, cortical ring, marrow, lateral service channels.
R=.40; bone=.17; marrow=.105; outer=.375; inner=.185
# sector half-angle: 60 degrees, around sagittal +/- y
half=np.pi/3
A=(outer**2-inner**2)*half
lever=2*np.sin(half)*(outer**3-inner**3)/(3*A)
# paired tendon circular sections in lateral corners of muscle-free sectors
tr=.036; tx=.285; ty=.095
# effective tendon couple: two tensile cables at positive y; negative pair for reverse
# use actual y lever, not radius proxy
Tarea=2*np.pi*tr**2

def material(x,y):
 x,y=np.broadcast_arrays(x,y);r=np.hypot(x,y);m=np.zeros(x.shape,np.uint8);m[r<R]=1;m[(r>=outer)&(r<R)]=2;m[r<bone]=3;m[r<marrow]=4
 a=np.arctan2(y,x);sector=(abs(np.cos(a))<=np.sin(half))&(r>=inner)&(r<outer)
 m[sector]=5
 for s in [-1,1]:
  for t in [-1,1]:m[(x-s*tx)**2+(y-t*ty)**2<tr**2]=6
 for s in [-1,1]:m[(x-s*.225)**2+y*y<.022**2]=7
 return m

def audit(load):
 if not np.isfinite(load) or load<0:raise ValueError('invalid load')
 moment=load*2.35*2
 active=A*250000*lever; passive=Tarea*20e6*ty
 I=np.pi/4*(bone**4-marrow**4); area=np.pi*(bone**2-marrow**2)
 return dict(load_N=load,design_moment_Nm=moment,active_capacity_Nm=active,passive_capacity_Nm=passive,combined_capacity_Nm=active+passive,capacity_ratio=(active+passive)/moment if moment else None,bone_nominal_stress_MPa=(2*load/area+moment*bone/I)/1e6)
