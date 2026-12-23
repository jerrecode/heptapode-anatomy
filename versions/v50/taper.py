import numpy as np,json,resource
from routing33 import frame,center
# Minimize section volume on a discrete grid subject to tensile and nominal stress limits.
def design(n=2001,load=22270.5,activation=.71,util_limit=.6,stress_limit=40e6):
 t=np.linspace(0,1,n); old=1-.7*t; M=load*2.35*(1-t)
 def metrics(s):
  tension=np.maximum(0,M-4269.654656*activation*s**3)/(.29*s)
  util=tension/(2*np.pi*.065**2*s*s*20e6)
  stress=(load+tension)/(np.pi*(.17**2-.105**2)*s*s)+M*.17*s/(np.pi/4*(.17**4-.105**4)*s**4)
  return util,stress
 lo=np.full(n,.3);hi=np.ones(n)
 assert np.all(metrics(hi)[0]<=util_limit) and np.all(metrics(hi)[1]<=stress_limit)
 for _ in range(50):
  mid=(lo+hi)/2;u,b=metrics(mid);ok=(u<=util_limit)&(b<=stress_limit);hi=np.where(ok,mid,hi);lo=np.where(ok,lo,mid)
 s=hi.copy();s[0]=1
 # enforce maximum taper gradient 1.4 per normalized length, never shrink below required
 for i in range(1,n):s[i]=max(s[i],s[i-1]-1.4/(n-1))
 for i in range(n-2,-1,-1):s[i]=max(s[i],s[i+1]-1.4/(n-1))
 speed=np.sqrt(2.35**2+(5.22*(1-t))**2);curv=2.35*5.22/speed**3
 def report(v):
  u,b=metrics(v);return dict(volume_m3=float(np.trapezoid(np.pi*.4**2*v*v*speed,t)),peak_util=float(max(u)),peak_stress_MPa=float(max(b)/1e6),curvature_bound=float(max(curv*.4*v)))
 assert max(metrics(s)[0])<=util_limit+1e-10;assert max(metrics(s)[1])<=stress_limit+.001
 return t,s,dict(baseline=report(old),adaptive=report(s),stations=n,activation=activation,load_N=load,profile=[ [float(t[i]),float(s[i])] for i in np.linspace(0,n-1,11,dtype=int)])
if __name__=='__main__':
 t,s,r=design();r['peak_rss_MiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024;json.dump(r,open('taper_report.json','w'),indent=2);print(json.dumps(r,indent=2))
