"""Conservative persistent peripheral oxygen state; one stage at a time."""
from dataclasses import dataclass
from pathlib import Path
import numpy as np,json
from perfusion44 import segment_volumes,O2_STORE,O2_IN,BASE_DEMAND,PS_DENSITY
from vascular45 import solve_body
from foot43 import Control
CAP=segment_volumes()*O2_STORE
SHAPE=(7,7,8)
@dataclass
class State:
    store:np.ndarray
    t:float=0.
    delivered:float=0.
    returned:float=0.
    consumed:float=0.
    unmet:float=0.
    initial:float=0.
    def __post_init__(self):
        self.store=np.asarray(self.store,float).copy()
        if self.store.shape!=SHAPE or not np.isfinite(self.store).all() or np.any(self.store<0) or np.any(self.store>CAP+1e-14):raise ValueError('store')
        if not np.isfinite([self.t,self.delivered,self.returned,self.consumed,self.unmet,self.initial]).all() or min(self.t,self.delivered,self.returned,self.consumed,self.unmet,self.initial)<0:raise ValueError('ledger')
    @classmethod
    def new(cls,fraction=.65):
        if not 0<=fraction<=1:raise ValueError('fraction')
        s=np.broadcast_to(CAP*fraction,SHAPE).copy()
        return cls(s,initial=float(s.sum()))
    def advance(self,flow,activation,duration,dt=.02,demand_scale=1.):
        flow=np.asarray(flow,float);activation=np.asarray(activation,float)
        if flow.shape!=SHAPE or activation.shape!=(7,7) or not np.isfinite(flow).all() or not np.isfinite(activation).all() or flow.min()<0 or activation.min()<0 or activation.max()>1 or not np.isfinite(demand_scale) or demand_scale<0 or not 0<dt<=.2 or not 0<=duration<=120:raise ValueError('stage')
        vol=segment_volumes()
        extraction_rate=flow*O2_IN*(-np.expm1(-PS_DENSITY*vol/np.maximum(flow,1e-30)))
        demand=demand_scale*BASE_DEMAND*(1+4*activation[...,None])*vol
        n=max(1,int(np.ceil(duration/dt)));h=duration/n
        # Exact refill toward capacity, symmetric split with limited consumption.
        # Both substeps are conservative and strictly bounded.
        for _ in range(n):
            first=np.minimum(self.store,demand*h/2);self.store-=first
            addition=(CAP-self.store)*(-np.expm1(-extraction_rate*h/CAP))
            self.store+=addition
            second=np.minimum(self.store,demand*h/2);self.store-=second
            incoming=float((flow*O2_IN*h).sum());used=float((first+second).sum())
            self.delivered+=incoming;self.returned+=incoming-float(addition.sum())
            self.consumed+=used;self.unmet+=max(0.,float((demand*h).sum())-used)
        self.t+=duration
    def residual(self):return self.initial+self.delivered-self.returned-self.consumed-float(self.store.sum())
    def save(self,path):
        data={**vars(self),'store':self.store.tolist(),'schema':'heptapod-peripheral-oxygen-v45'}
        Path(path).write_text(json.dumps(data,separators=(',',':')))
    @classmethod
    def restore(cls,path):
        d=json.loads(Path(path).read_text())
        if d.pop('schema',None)!='heptapod-peripheral-oxygen-v45':raise ValueError('schema')
        s=cls(**d)
        if abs(s.residual())>1e-9:raise ValueError('inconsistent ledger')
        return s

def stages(dt=.02,demand_scale=1.):
    s=State.new();out=[]
    scenarios=[('rest',0.,.15,0.,4.),('grip',.5,.65,3500.,5.),('sealed',1.,.85,6500.,5.),('recovery',0.,.10,0.,8.)]
    for name,c,a,ext,dur in scenarios:
        controls=[[Control(c,1.,.82)]*7 for j in range(7)]
        activation=np.full((7,7),a);activation[3,2]=min(1,a+.12)
        sol=solve_body(controls,activation,external=ext)
        s.advance(np.maximum(sol['flow'],0),activation,dur,dt,demand_scale)
        out.append(dict(stage=name,time_s=s.t,total_flow_ml_s=float(sol['flow'].sum()*1e6),mean_O2=float(np.mean(s.store/CAP)),min_O2=float(np.min(s.store/CAP)),unmet_mol=s.unmet,conservation_mol=s.residual(),KCL_m3_s=sol['max_kcl']))
    return s,out
if __name__=='__main__':
    import time,resource
    t=time.perf_counter();s,out=stages();fine,_=stages(.01)
    assert abs(s.residual())<1e-10
    s.save('oxygen45_checkpoint.json');assert np.array_equal(State.restore('oxygen45_checkpoint.json').store,s.store)
    # Candidate calibration, not evidence: target minimum 65% equilibrium
    # oxygen reserve for the reference resting workload.
    a=np.full((7,7),.15);a[3,2]=.27
    q=solve_body([[Control(0,1,.82)]*7 for _ in range(7)],a)['flow'];v=segment_volumes()
    ext=q*O2_IN*(-np.expm1(-PS_DENSITY*v/np.maximum(q,1e-30)))
    scale=float(np.min(.35*ext/(BASE_DEMAND*(1+4*a[...,None])*v)))
    calibrated,st=stages(demand_scale=scale)
    calibrated.save('oxygen45_low_demand_checkpoint.json')
    d=dict(stages=out,candidate_demand_scale=scale,candidate_stages=st,timestep_halving=float(np.max(abs(s.store-fine.store)/CAP)),peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,elapsed_s=time.perf_counter()-t)
    Path('physiology45_report.json').write_text(json.dumps(d,indent=2));print(json.dumps(d,indent=2))
