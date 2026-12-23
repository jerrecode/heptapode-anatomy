"""Refinement sensitivity of staggered physiology under lower initial oxygen."""
import numpy as np,json,time
from pathlib import Path
from motor46 import State
from physiology45 import State as Oxygen,CAP
from simulate46 import command,capacity,DEMAND_SCALE
from vascular45 import solve_body
def run(interval):
    s=State.new();o=Oxygen.new(.35);out=[]
    for name in ('approach','hold'):
        q,stop,gf,flags=command(name)
        for block in range(round(2/interval)):
            cap=capacity(o);num=round(interval/.01);h=interval/num
            a=np.zeros((7,7));p=a.copy()
            for i in range(num):
                s.advance(q,stop,gf,h,cap);m=s.observe(stop,cap)
                a+=m['mean_activation'];p+=m['external_Pa']
            sol=solve_body(s.controls(),a/num,external=p/num)
            o.advance(np.maximum(sol['flow'],0),a/num,interval,demand_scale=DEMAND_SCALE)
        out.append((s.q.copy(),s.observe(stop)['contact_N'].copy(),o.store.copy()/CAP))
    return out,o.residual()
if __name__=='__main__':
    tt=time.perf_counter();a,ra=run(.5);b,rb=run(.25)
    report=dict(intervals_s=[.5,.25],duration_s=4,initial_reserve_fraction=.35,
       max_stage_coordinate_difference=float(max(np.max(abs(x[0]-y[0])) for x,y in zip(a,b))),
       max_stage_contact_difference_N=float(max(np.max(abs(x[1]-y[1])) for x,y in zip(a,b))),
       max_stage_oxygen_fraction_difference=float(max(np.max(abs(x[2]-y[2])) for x,y in zip(a,b))),
       max_oxygen_conservation_residual_mol=max(abs(ra),abs(rb)),elapsed_s=time.perf_counter()-tt,
       scope='Short lower-oxygen sensitivity only; not a full convergence proof.')
    assert report['max_oxygen_conservation_residual_mol']<1e-10
    Path('coupling46_report.json').write_text(json.dumps(report,indent=2));print(report)
