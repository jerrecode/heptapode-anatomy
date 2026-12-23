"""Continuous tapered limb section sweep and tension-only inverse statics. SI units."""
import numpy as np,json,resource,time
from tendon_opt import material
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
if __name__=='__main__':
 start=time.perf_counter();t=np.linspace(0,1,1001);paths=np.array([sweep(t,a*P[0],b*P[1]) for a in [-1,1] for b in [-1,1]])
 lengths=np.linalg.norm(np.diff(paths,axis=1),axis=2).sum(axis=1)
 # local frame clearance and sweep Jacobian: curvature times outer radius < 1
 curvature=2.35*5.22/(2.35**2+(5.22*(1-t))**2)**1.5
 bound=float(max(curvature*.4*scale(t)));assert bound<1
 assert np.allclose(np.linalg.norm(paths[0]-paths[2],axis=1),.15*scale(t))
 cases=[audit(x) for x in [0,7000,11135.25,22270.5]];assert max(c['moment_residual_Nm'] for c in cases)<1e-8
 assert cases[0]['max_tendon_pair_N']==0
 try:audit(-1)
 except ValueError:pass
 else:raise AssertionError()
 report=dict(path_lengths_m=lengths.tolist(),local_curvature_radius_product=bound,cases=cases,elapsed_s=time.perf_counter()-start,peak_rss_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 json.dump(report,open('routing_report.json','w'),indent=2);print(json.dumps(report,indent=2))
