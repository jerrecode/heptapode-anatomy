"""Screen candidate proximal tendon and passive support designs; SI units."""
import numpy as np,json,time,resource
import support

def screen(load, radius, fraction, lever_ratio, passive, safety=2):
    if not np.isfinite([load,radius,fraction,lever_ratio,passive,safety]).all() or load<0 or radius<=0 or not 0<fraction<1 or not 0<lever_ratio<=1 or not 0<=passive<=1 or safety<1: raise ValueError('invalid design')
    moment=load*2.35*safety
    lever=radius*lever_ratio
    muscle=moment*(1-passive)/lever
    ligament=moment*passive/lever
    # screening assumptions, not measured alien material properties
    am=muscle/250000; al=ligament/20e6
    available=np.pi*radius**2*fraction
    # reserve 30% of allocated area for antagonists
    used=am/.7+al
    return dict(radius_m=radius,lever_ratio=lever_ratio,passive_fraction=passive,moment_Nm=moment,muscle_N=muscle,passive_N=ligament,muscle_area_m2=am,passive_area_m2=al,available_m2=available,used_m2=used,feasible=bool(used<=available),utilization=used/available)

def main():
    start=time.perf_counter()
    loads=[max(support.solve(**kw)['loads_N']) for kw in [{},dict(com=(.7,.3)),dict(enabled=[0,1,1,1,1,1,1]),dict(terrain=[.002,0,0,-.001,0,0,0])]]
    worst=max(loads); results=[]
    for passive in [0,.5,.75,.9,.95]:
        candidates=[screen(worst,float(r),.6,float(l),passive) for r in np.linspace(.24,.8,113) for l in [.56,.7,.85]]
        valid=[x for x in candidates if x['feasible']]
        results.append(dict(passive=passive,minimum=min(valid,key=lambda x:(x['radius_m'],x['utilization'])) if valid else None, tested=len(candidates)))
    assert screen(0,.24,.6,.56,0)['used_m2']==0
    assert not screen(worst,.24,.6,.56,0)['feasible']
    for row in results:
        x=row['minimum']
        if x: assert abs((x['muscle_N']+x['passive_N'])*x['radius_m']*x['lever_ratio']-x['moment_Nm'])<1e-8
    try:screen(-1,.24,.6,.56,0)
    except ValueError:pass
    else:raise AssertionError('negative load accepted')
    report=dict(loads_N=loads,worst_N=worst,results=results,seconds=time.perf_counter()-start,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    json.dump(report,open('redesign_report.json','w'),indent=2);print(json.dumps(report,indent=2))
if __name__=='__main__':main()
