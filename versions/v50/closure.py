import numpy as np,json,resource
from pathlib import Path
from bundle import closed_radius,support,RI
# Exact equal-area sector mapping, separated by radial translations during opening.
# q is normalized radial area coordinate; v is angular coordinate within a sector.
def forward(q,v,t,j,closure=1,stretch=1):
    if not 0<=closure<=1 or not .7<=stretch<=1.4: raise ValueError('control')
    q,v,t=np.broadcast_arrays(q,v,t)
    a=2*np.pi*j/7; b=a+(v-.5)*2*np.pi/7
    r=closed_radius(t,stretch)*np.sqrt(q)
    offset=(1-closure)*(.25+.78*t*stretch)
    return np.stack((r*np.cos(b)+offset*np.cos(a),r*np.sin(b)+offset*np.sin(a),.78*t*stretch),axis=-1)
# Conservative pressure transmission sensitivity, not a measured tissue law.
def isolation(load,transmission=.01,activation=0):
    if not 0<=transmission<=1 or not 0<=activation<=1: raise ValueError('control')
    s=support(load); p=(s['core_N']+transmission*s['ring_N'])/(np.pi*RI**2)
    return dict(**s,indirect_pressure_Pa=p,reservoir_gauge_Pa=2800+30000*activation+p)
def main():
    rng=np.random.default_rng(42); q,v,t=rng.uniform(.01,.99,(3,10000)); eps=1e-6
    errors=[]
    for c in [0,.5,.93,1]:
      for s in [.7,1,1.4]:
        x=forward(q,v,t,0,c,s); J=np.stack([(forward(q+eps,v,t,0,c,s)-forward(q-eps,v,t,0,c,s))/(2*eps),(forward(q,v+eps,t,0,c,s)-forward(q,v-eps,t,0,c,s))/(2*eps),(forward(q,v,t+eps,0,c,s)-forward(q,v,t-eps,0,c,s))/(2*eps)],axis=-1)
        expected=np.pi/7*closed_radius(t,s)**2*.78*s
        errors.append(float(np.max(np.abs(np.linalg.det(J)/expected-1))))
    assert max(errors)<1e-7
    cases=[isolation(49000/n) for n in [7,4,2,1]]+[isolation(98000)]
    report=dict(max_relative_jacobian_error=max(errors),samples=120000,cases=cases,peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    Path(__file__).with_name('closure_report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':main()
