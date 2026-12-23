import numpy as np
import json, resource
from pathlib import Path
# Seven independent constant-volume tapered hydrostats per foot.
L=.78; R=.105; HUB=.32; ROOT=.25

def geometry(closure=0.,bend=0.,stretch=1.,azimuth=0.,n=101):
    if not np.isfinite([closure,bend,stretch,azimuth]).all() or not 0<=closure<=1 or not .7<=stretch<=1.4 or abs(bend)>1: raise ValueError('invalid control')
    t=np.linspace(0,1,n); ds=L*stretch/(n-1)
    # Fold distally, not into the central hub. Positive z points away from sole.
    angle=closure*np.pi/2*(1-np.exp(-6*t))+bend*t
    mid=(angle[:-1]+angle[1:])/2
    radial=ROOT+np.r_[0,np.cumsum(ds*np.cos(mid))]
    z=np.r_[0,np.cumsum(ds*np.sin(mid))]
    p=np.column_stack((radial*np.cos(azimuth),radial*np.sin(azimuth),z))
    radius=R*(1-.65*t)/np.sqrt(stretch)
    return p,radius

def foot(controls):
    controls=np.asarray(controls,float)
    if controls.shape!=(7,3):raise ValueError('expected seven independent controls')
    return [geometry(*c,azimuth=i*2*np.pi/7) for i,c in enumerate(controls)]

def audit(parts):
    clearance=float('inf')
    for i,(p,r) in enumerate(parts):
        for q,s in parts[i+1:]:
            clearance=min(clearance,float(np.min(np.linalg.norm(p[:,None]-q[None,:],axis=2)-r[:,None]-s[None,:])))
    return clearance

def main():
    cases={}; volume=np.pi*R**2*L*(1-.65+.65**2/3)
    for name,c in [('spread',0),('half',.5),('closed',1)]:
        parts=foot([[c,0,1]]*7); p,r=parts[0]
        cases[name]={'diameter_m':float(2*np.max(np.linalg.norm(p[:,:2],axis=1)+r)), 'height_m':float(np.max(p[:,2]+r)), 'sampled_clearance_m':audit(parts)}
        assert np.max(abs(np.linalg.norm(np.diff(p,axis=0),axis=1)-L/100))<1e-12
    for s in [.7,1,1.4]:
        p,r=geometry(.5,0,s); assert abs(np.trapezoid(np.pi*r*r,dx=L*s/100)-volume)<1e-6
    cases['independent']= {'sampled_clearance_m':audit(foot([[i/6,0,1] for i in range(7)]))}
    report={'cases':cases,'digit_volume_m3':volume,'peak_RSS_MiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024}
    Path(__file__).with_name('gripper_report.json').write_text(json.dumps(report,indent=2)); print(json.dumps(report,indent=2))
if __name__=='__main__':main()
