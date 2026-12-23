"""Candidate segmented plantar collar around fixed radial vascular corridors.
Bone-like support is segmented in fixed angular corridors; a shallow outer
cartilage transition provides clearance at the most flattened digit root. No FEM claims.
"""
import numpy as np
from heptapod.anatomy.foot43 import hub_material, flat, RI,RO,H,K,GAP,KC,support
WIDTH=.038 # candidate; optimized by sweep45.py
DORSAL=.258
def material(p,load=7000.,terrain=flat,origin=(0.,0.),width=WIDTH):
    p=np.asarray(p,float);x,y,z=np.moveaxis(p,-1,0);x=x-origin[0];y=y-origin[1]
    rz=z-terrain(p[...,0],p[...,1]);r=np.hypot(x,y)
    m=hub_material(p,load,terrain,origin)
    # New soft dorsal cuff, continuing the old hub envelope.
    m=np.where((r<=.36)&(rz>.21)&(rz<=DORSAL),np.where(r>.347,6,3),m)
    # Fixed apertures in bone-like collar: alternate seven stiff sectors
    # and seven soft radial channels. Do not remove cushion or cartilage.
    da=(np.arctan2(y,x)+np.pi/7)%(2*np.pi/7)-np.pi/7
    channel=(abs(r*np.sin(da))<=width)&(r>=.075)
    m=np.where((m==9)&channel,3,m)
    # Thin compliant transition at the outer edge of the upper cartilage,
    # avoids squeezing the most flattened extended arterial root.
    ht=H-support(load)['compression_m']
    m=np.where((m==8)&channel&(r>=.275)&(rz>=.75*ht),3,m)
    return m.astype(np.uint8)

def fractions(width=WIDTH):
    # Horizontal area fractions removed by seven radial strips in annuli.
    from numpy.polynomial.legendre import leggauss
    x,w=leggauss(128)
    def retained(lo,hi):
        r=(lo+hi)/2+x*(hi-lo)/2
        a=np.minimum(np.arcsin(np.minimum(width/r,1)),np.pi/7)
        remain=1-7*a/np.pi
        return float(np.sum(w*r*remain)*(hi-lo)/(hi*hi-lo*lo))
    return dict(collar=retained(RI,RO),dorsal_plate=retained(.075,RO))
def support_estimate(load,width=WIDTH):
    # Series stiffness correction using V44 bone-like E=10 GPa.
    # This neglects stress concentration, buckling, shear and fatigue.
    area=np.pi*(RO**2-RI**2);frac=fractions(width)['collar']
    bK=1e10*area*frac/(.16-H)
    k=1/(1/K+1/bK)
    d=load/k if load<=k*GAP else (load+KC*GAP)/(k+KC)
    return dict(remaining_area_fraction=frac,axial_stiffness_N_m=k,compression_m=d,margin_m=GAP-d,nominal_bone_stress_Pa=load/(area*frac),legacy_compression_m=support(load)['compression_m'])
