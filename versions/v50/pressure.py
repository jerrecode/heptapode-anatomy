"""SI lumped pressure model, geometry-derived capacities, seven check-valved branches."""
import numpy as np
import json, resource
import hybrid as h

def capacity(name):
 p=next(p for p in h.b.P if p['name']==name+'.lumen' and p['mat']==h.b.I['ink'] and p['kind']=='ell')
 return 4*np.pi/3*np.prod(p['r'])

def simulate(dt=.001,duration=12,activation=1.):
 if not 0<dt<=.01 or duration<=0 or not 0<=activation<=1: raise ValueError('invalid settings')
 cap=capacity('central ink storage'); caps=np.array([capacity(f'radial{i}.foot.ink reservoir') for i in range(7)])
 lengths=np.array([np.linalg.norm(np.diff(p,axis=0),axis=1).sum() for p in h.paths]); R=8*.02*lengths/(np.pi*.006**4)
 v=.7*caps; c=.7*cap; initial=c+v.sum(); emitted=np.zeros(7); produced=0.; trace=[]; peak=0.; reverse=0.
 for k in range(round(duration/dt)):
  t=k*dt; a=activation*((t>=1+np.arange(7)*.7)&(t<1.5+np.arange(7)*.7)); pc=2000+8000*c/cap; p=4000*v/caps+30000*a
  prod=min(2e-6*dt,cap-c); c+=prod; produced+=prod
  # gravity head from central reservoir to plantar chamber; pressure relative to ambient.
  q=np.maximum(pc-p+1050*4.9*(h.STORAGE[2]-.065)-1000,0)/R
  refill=np.minimum(q*dt,caps-v); refill=np.where(a>0,0,refill); refill*=min(1,c/max(refill.sum(),1e-30)); c-=refill.sum();v+=refill
  # Effective aperture, smaller than the anatomical duct, set by sphincter.
  out=np.minimum(.65*np.pi*(.002*a)**2*np.sqrt(2*np.maximum(p,0)/1050)*dt,v);v-=out;emitted+=out;peak=max(peak,float(p.max()))
  if k%max(1,round(.02/dt))==0:trace.append([t,c*1e6,*list(v*1e6),*list(p/1000),*list(emitted*1e6)])
  assert c>=-1e-15 and np.all(v>=-1e-15) and np.all(v<=caps+1e-15)
 return dict(capacity_central_ml=cap*1e6,capacity_foot_ml=(caps*1e6).tolist(),length_m=lengths.tolist(),initial_ml=initial*1e6,produced_ml=produced*1e6,emitted_ml=(emitted*1e6).tolist(),remaining_ml=(c+v.sum())*1e6,balance_error_ml=(initial+produced-c-v.sum()-emitted.sum())*1e6,peak_kpa=peak/1000,trace=trace)
if __name__=='__main__':
 a=simulate(); b=simulate(.0005); z=simulate(activation=0); assert sum(z['emitted_ml'])==0; assert abs(a['balance_error_ml'])<1e-7; assert abs(b['balance_error_ml'])<1e-7
 try:simulate(dt=0);raise AssertionError('invalid accepted')
 except ValueError:pass
 report={k:v for k,v in a.items() if k!='trace'};report['step_halving_emission_difference_ml']=abs(sum(a['emitted_ml'])-sum(b['emitted_ml']));report['peak_rss_mib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
 json.dump(report,open('pressure_report.json','w'),indent=2);json.dump(a['trace'],open('pressure_trace.json','w'));print(report)
