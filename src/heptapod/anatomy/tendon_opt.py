"""Optimize disjoint circular tendon placement and integrate actual remaining muscle area."""
import numpy as np
from heptapod.anatomy.section_design import R, bone, marrow, outer, inner, A, lever
# Four symmetric tendons; muscle sectors are carved around tendon sheaths.
def evaluate(x,y,r):
    if np.hypot(x,y)+r+.008>outer or np.hypot(x,y)-r-.008<bone or min(x,y)<r+.008:return None
    if np.hypot(x-.225,y)<r+.030:return None
    # conservative subtract entire two sheath disks from positive muscle sector
    muscle=max(0,A*lever-2*np.pi*(r+.008)**2*y)
    return 250000*muscle+2*np.pi*r*r*20e6*y

def material(x,y,p):
    a,b,r=p; x,y=np.broadcast_arrays(x,y);d=np.hypot(x,y);m=np.zeros(x.shape,np.uint8);m[d<R]=1;m[(d>=outer)&(d<R)]=2;m[d<bone]=3;m[d<marrow]=4
    m[(abs(x)<=np.sqrt(3)*abs(y))&(d>=inner)&(d<outer)]=5
    for s in [-1,1]:
        for t in [-1,1]:
            q=np.hypot(x-s*a,y-t*b);m[q<r+.008]=1;m[q<r]=6
        m[np.hypot(x-s*.225,y)<.022]=7
    return m
