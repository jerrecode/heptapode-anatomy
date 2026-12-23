import numpy as np
from heptapod.anatomy.gripper import R
# Closed configuration: seven equal-area sectors sharing boundaries, no central void.
def closed_radius(t,stretch=1.):
    if not .7<=stretch<=1.4: raise ValueError('stretch')
    return np.sqrt(7)*R*(1-.65*np.asarray(t))/np.sqrt(stretch)
def owner(x,y,t,stretch=1.):
    x,y,t=np.broadcast_arrays(x,y,t)
    a=np.mod(np.arctan2(y,x)+np.pi/7,2*np.pi)
    return np.where((t>=0)&(t<=1)&(np.hypot(x,y)<=closed_radius(t,stretch)),np.minimum(6,np.floor(a/(2*np.pi/7))).astype(int)+1,0)
# Load bypass: annular support plus recessed isolated central chamber.
RO=.30; RI=.14; H=.055; E=3e6; GAP=.018; KC=8e4
AREA=np.pi*(RO**2-RI**2)
def support(load):
    if not np.isfinite(load) or load<0: raise ValueError('load')
    k=AREA*E/H
    d=load/k
    if d>GAP: d=(load+KC*GAP)/(k+KC)
    if d>H*.5: raise ValueError('compression outside model')
    core=KC*max(0,d-GAP)
    return dict(load_N=load,compression_mm=d*1000,ring_N=k*d,core_N=core,core_pressure_upper_Pa=core/(np.pi*RI**2),remaining_clearance_mm=max(0,GAP-d)*1000)
