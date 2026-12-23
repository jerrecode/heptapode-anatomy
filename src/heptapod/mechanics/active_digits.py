"""Reduced-order active muscle equilibrium, with volume-preserving V24 map."""
import numpy as np
# Generalized coordinates: axial strain, tip shear displacement, twist.
# Positive transverse activation elongates; longitudinal activation shortens.
K=np.array([1800., 2400., 8.]) # N, N/m, Nm/rad; provisional

def solve(longitudinal=0.,transverse=0.,dorsal=0.,ventral=0.,helical=0.,tip_load=0.):
 a=np.array([longitudinal,transverse,dorsal,ventral,helical,tip_load],float)
 if not np.all(np.isfinite(a)) or np.any(a[:4]<0) or np.any(a[:4]>1) or abs(helical)>1 or tip_load<0: raise ValueError('invalid activation/load')
 # Generalized active forces; passive nonlinear restoring force.
 f=np.array([600*(transverse-longitudinal), 180*(dorsal-ventral)+tip_load, 5*helical])
 scale=np.array([.35,.10,1.]); lo=np.array([-.35,-.04,-1.]); hi=np.array([.5,.12,1.])
 def passive(q):return K*(q+q**3/scale**2)
 for _ in range(60):
  mid=(lo+hi)/2; mask=passive(mid)<f;lo=np.where(mask,mid,lo);hi=np.where(mask,hi,mid)
 q=(lo+hi)/2
 return dict(stretch=1+q[0],bend=q[1],twist=q[2],residual=(f-passive(q)).tolist())
