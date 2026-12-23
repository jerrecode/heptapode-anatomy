import numpy as np,json,resource
from pathlib import Path
from gripper import L,R
# Closed configuration: seven equal-area sectors sharing boundaries, no central void.
def closed_radius(t,stretch=1.):
    if not .7<=stretch<=1.4: raise ValueError('stretch')
    return np.sqrt(7)*R*(1-.65*np.asarray(t))/np.sqrt(stretch)
def owner(x,y,t,stretch=1.):
    x,y,t=np.broadcast_arrays(x,y,t)
    a=np.mod(np.arctan2(y,x)+np.pi/7,2*np.pi)
    return np.where((t>=0)&(t<=1)&(np.hypot(x,y)<=closed_radius(t,stretch)),np.minimum(6,np.floor(a/(2*np.pi/7))).astype(int)+1,0)
# Load bypass: annular support plus recessed isolated central chamber.
RO=.30; RI=.14; H=.055; E=3e6; GAP=.018; KC=8e4
AREA=np.pi*(RO**2-RI**2)
def support(load):
    if not np.isfinite(load) or load<0: raise ValueError('load')
    k=AREA*E/H
    d=load/k
    if d>GAP: d=(load+KC*GAP)/(k+KC)
    if d>H*.5: raise ValueError('compression outside model')
    core=KC*max(0,d-GAP)
    return dict(load_N=load,compression_mm=d*1000,ring_N=k*d,core_N=core,core_pressure_upper_Pa=core/(np.pi*RI**2),remaining_clearance_mm=max(0,GAP-d)*1000)
def main():
    t=np.linspace(0,1,10001); volume=np.pi*R**2*L*(1-.65+.65**2/3)
    for s in [.7,1,1.4]:
        assert abs(np.trapezoid(np.pi*closed_radius(t,s)**2/7,t)*L*s-volume)<1e-9
    a=np.linspace(0,2*np.pi,7000,endpoint=False)+.00001
    for z in [0,.5,1]:
        r=closed_radius(z)*.99; ids=owner(r*np.cos(a),r*np.sin(a),z); assert np.all(ids>0); assert np.all(np.bincount(ids,minlength=8)[1:]==1000)
    cases=[support(49000/n) for n in [7,4,2,1]]+[support(98000)]
    for c in cases: assert abs(c['ring_N']+c['core_N']-c['load_N'])<1e-8
    report=dict(closed_root_diameter_m=float(2*closed_radius(0)),closed_tip_diameter_m=float(2*closed_radius(1)),digit_volume_L=volume*1000,load_cases=cases,peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    Path(__file__).with_name('bundle_report.json').write_text(json.dumps(report,indent=2)); print(json.dumps(report,indent=2))
if __name__=='__main__':main()
