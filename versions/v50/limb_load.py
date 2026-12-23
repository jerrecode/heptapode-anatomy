"""Inverse statics of inherited 24-segment limb. SI units; no forward dynamics."""
import numpy as np, json, resource, time
import support

def audit(load, stress=250000., lever_ratio=.56, muscle_ratio=.19):
    if not np.isfinite([load,stress,lever_ratio,muscle_ratio]).all() or load<0 or min(stress,lever_ratio,muscle_ratio)<=0: raise ValueError('invalid parameters')
    t=np.arange(24)/24; r=.24-.12*t
    x=.32+2.35*t
    moment=load*(2.67-x)
    lever=r*lever_ratio; area=np.pi*(r*muscle_ratio)**2
    force=moment/lever; capacity=stress*area
    return dict(moment_Nm=moment.tolist(),muscle_N=force.tolist(),activation_required=(force/capacity).tolist(),required_area_m2=(force/stress).tolist(),max_supported_N=float(np.min(capacity*lever/(2.67-x))),root_equivalent_muscle_radius_m=float(np.sqrt(force[0]/stress/np.pi)))

def main():
    start=time.perf_counter(); cases={}
    for name,kw in [('centered',{}),('offset',dict(com=(.7,.3))),('raised',dict(enabled=[0,1,1,1,1,1,1])),('uneven',dict(terrain=[.002,0,0,-.001,0,0,0]))]:
        loads=support.solve(**kw)['loads_N']; limbs=[audit(f) for f in loads]; cases[name]=dict(loads_N=loads,limbs=limbs,peak_activation=max(max(l['activation_required']) for l in limbs))
    assert max(audit(0)['muscle_N'])==0
    assert np.allclose(np.array(audit(200)['muscle_N']),2*np.array(audit(100)['muscle_N']))
    for f in [100,7000,11000]:
        a=audit(f); assert np.allclose(np.array(a['muscle_N'])*(.24-.12*np.arange(24)/24)*.56,a['moment_Nm'])
    try:audit(-1)
    except ValueError:pass
    else:raise AssertionError('negative load accepted')
    report=dict(cases=cases,seconds=time.perf_counter()-start,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    with open('limb_report.json','w') as f:json.dump(report,f,indent=2)
    print({k:v['peak_activation'] for k,v in cases.items()},audit(7000)['max_supported_N'],audit(7000)['root_equivalent_muscle_radius_m'],report['peak_rss_mib'])
if __name__=='__main__':main()
