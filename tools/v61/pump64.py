"""Experimental closed circulation. L, kPa, s. Parameters are hypotheses."""
import json
from pathlib import Path
import numpy as np

def beat(n=600, cycles=24, drive=1., branch=None):
    if n<300 or cycles<1 or not 0<=drive<=1:
        raise ValueError('invalid integration parameters')
    report=json.loads(Path('versions/v59/report59.json').read_text())
    demand=report['physiology']['demand']
    period=60/(.65*demand['hr_max'])
    dt=period/n
    # right atrium, right ventricle, pulmonary bed, left atrium,
    # left ventricle, systemic arteries, systemic veins
    names=['right atrium','right ventricle','left atrium','left ventricle']
    sizes=np.array([report['organs'][k]['lumen_L'] for k in names])
    total=demand['blood_L']
    a,b,c,d=sizes*.70
    rest=total-a-b-c-d
    v=np.array([a,b,.18*rest,c,d,.19*rest,.63*rest])
    zero=v*np.array([.25,.25,.65,.25,.25,.65,.65])
    conduct=np.array([50,22,4,50,12,.85,19])
    if branch is not None:
        v[6]-=branch.volume
    frames=[]
    error=0.
    for i in range(n*cycles):
        u=2*np.pi*(i%n)/n
        atrial=drive*(.5+.5*np.cos(u))**8
        vent=drive*(.5+.5*np.cos(u-1.85))**4
        e=np.array([.075+.13*atrial,.035+.50*vent,.04,.10+.14*atrial,
                    .04+1.6*vent,.17,.005])
        p=e*(v-zero)
        flow=conduct*(p-np.roll(p,-1))
        flow[[0,1,3,4]]=flow[[0,1,3,4]].clip(min=0)
        inlet=outlet=0.
        if branch is not None:
            inlet,outlet=branch.step(dt,i/n,p[6],p[0])
            flow[6]*=.995  # divert a small territory through the explicit branch
        if i>=n*(cycles-1):
            frames.append(np.r_[v,p,flow])
        v+=dt*(np.roll(flow,1)-flow)
        if branch is not None:
            v[6]-=dt*inlet
            v[0]+=dt*outlet
        error=max(error,abs(v.sum()+(branch.volume if branch is not None else 0)-total))
        if v.min()<=0 or not np.isfinite(v).all():
            raise ArithmeticError('unstable pump')
    data=np.array(frames)
    return period,data,error,float(abs(v-data[0,:7]).max())

def motion():
    period,data,error,drift=beat()
    pair=data[:,[0,1]]+data[:,[3,4]]
    return period,(pair.max(0)-pair)/np.ptp(pair,axis=0)

if __name__=='__main__':
    results=[]
    for n in (600,1200):
        period,data,error,drift=beat(n)
        stroke=period*data[:,18].mean()
        print(n,stroke,error,drift)
        assert error<1e-8 and drift<.1 and stroke>0
        assert data[:,[14,15,17,18]].min()>=0
        results.append(stroke)
    assert abs(results[1]/results[0]-1)<.02
