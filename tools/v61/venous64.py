"""One-way cardiac forcing of three compliant check valves, kPa, L, seconds."""
import numpy as np
from pump64 import beat

def run(n=600, fixed=None):
    period,x,*_=beat(n)
    dt=period/n
    # Hypothetical atrial pressure transmission and reservoir heads.
    ring=x[:,13]+.24*(x[:,7]-x[:,7].mean())
    source=ring.mean()+np.array([.025,.036])
    compliance=.018
    middle=source[1]-.018
    aperture=np.full(3,.30)
    area=np.pi*(np.array([10.05,15.05,15.05])*1e-3)**2
    trace=[]
    for i in range(6*n):
        p=ring[i%n]
        dp=np.array([source[0]-p,source[1]-middle,middle-p])
        # Overdamped spring with opening stops. Leave a finite leakage area.
        goal=np.clip(.09+dp*12,.09,.67)
        aperture+=(goal-aperture)*(-np.expm1(-dt/.045))
        if fixed is not None:
            aperture.fill(fixed)
        flow=1000*.62*area*aperture**2*np.sign(dp)*np.sqrt(2000*abs(dp)/1050)
        if i>=5*n:
            trace.append(np.r_[aperture,dp,flow,middle])
        middle+=dt*(flow[1]-flow[2])/compliance
    t=np.array(trace)
    residual=(middle-t[0,9])*compliance-dt*(t[:,7]-t[:,8]).sum()
    assert abs(residual)<1e-10 and np.isfinite(t).all()
    return period,t

if __name__=='__main__':
    vols=[]
    for n,fixed in [(600,None),(1200,None),(600,.67)]:
        T,z=run(n,fixed)
        q=z[:,[6,8]]
        forward=np.maximum(q,0).sum(0)*T/n
        reverse=np.maximum(-q,0).sum(0)*T/n
        print(n,fixed,'mL forward',forward*1000,'reverse',reverse*1000,'apertures',z[:,:3].min(0),z[:,:3].max(0))
        vols.append(np.r_[forward,reverse])
    assert np.max(abs(vols[0]/vols[1]-1))<.05
    assert np.all(vols[0][2:]<vols[2][2:])
