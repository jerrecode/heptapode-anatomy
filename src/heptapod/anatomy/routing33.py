"""Continuous tapered limb section sweep and tension-only inverse statics. SI units."""
import numpy as np
P=(.075,.29,.065)
# Smooth centerline, straight radial x coordinate; vertical quadratic profile.
def center(t):
 t=np.asarray(t);return np.stack((.32+2.35*t,np.zeros_like(t),.17+2.61*(1-t)**2),axis=-1)
def frame(t):
 t=np.asarray(t);v=np.stack((np.full_like(t,2.35),np.zeros_like(t),-5.22*(1-t)),axis=-1);v/=np.linalg.norm(v,axis=-1,keepdims=True);return np.stack((-v[...,2],np.zeros_like(t),v[...,0]),axis=-1)
def scale(t):return 1-.7*np.asarray(t)
def sweep(t,u,v):
 t,u,v=np.broadcast_arrays(t,u,v);return center(t)+scale(t)[...,None]*(u[...,None]*np.array([0,1,0])+v[...,None]*frame(t))
def audit(load):
 if not np.isfinite(load) or load<0:raise ValueError('invalid load')
 t=np.linspace(0,1,241);s=scale(t);M=load*2.35*(1-t);lever=.29*s*frame(t)[:,2] # not used: local sagittal moment arm is perpendicular to tangent
 lever=.29*s
 active=4269.654656*s**3;capacity=2*np.pi*.065**2*s*s*20e6
 # tension required in loaded pair, not both opposing pairs
 tension=np.maximum(0,M-active)/lever
 area=np.pi*(.17**2-.105**2)*s*s;I=np.pi/4*(.17**4-.105**4)*s**4
 stress=(load+tension)/area+M*.17*s/I # conservative scalar screening, not full section equilibrium
 return dict(load_N=load,max_tendon_utilization=float(np.max(tension/capacity)),max_nominal_bone_stress_MPa=float(max(stress)/1e6),max_tendon_pair_N=float(max(tension)),worst_station=float(t[np.argmax(tension/capacity)]),moment_residual_Nm=float(max(abs(np.minimum(M,active)+tension*lever-M))))
