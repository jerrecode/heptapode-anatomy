"""Reduced-order active muscle equilibrium, with volume-preserving V24 map."""
import numpy as np, digits as d, json, resource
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

def main():
 cases=[solve(),solve(longitudinal=1),solve(transverse=1),solve(dorsal=1),solve(ventral=1),solve(helical=1),solve(tip_load=100)]
 assert cases[1]['stretch']<1<cases[2]['stretch'];assert cases[3]['bend']>0>cases[4]['bend'];assert cases[5]['twist']>0
 rng=np.random.default_rng(42);err=0.;res=0.
 for _ in range(1000):
  a=rng.random(4);r=solve(*a,helical=rng.uniform(-1,1),tip_load=rng.uniform(0,100));res=max(res,max(abs(np.array(r['residual']))));p=rng.uniform([0,-d.R,-d.R],[d.L,d.R,d.R],(100,3));kw={k:r[k] for k in ('stretch','bend','twist')};err=max(err,float(np.max(abs(d.inverse(d.deform(p,**kw),**kw)-p))))
 assert err<1e-12
 # Residual may be nonzero at coordinate limits; report rather than hide.
 report=dict(cases=cases,random_cases=1000,roundtrip_points=100000,max_inverse_error_m=err,max_generalized_residual=res,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 json.dump(report,open('active_report.json','w'),indent=2);print(report)
if __name__=='__main__':main()
