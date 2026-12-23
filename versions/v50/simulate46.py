"""Sequential motor/perfusion/oxygen coupling; fixed primary limbs, SI."""
from pathlib import Path
import numpy as np,json,time,resource
from motor46 import State,SHAPE,LO,HI,sealing_command
from physiology45 import State as Oxygen,CAP
from vascular45 import solve_body
DEMAND_SCALE=json.loads(Path(__file__).with_name('physiology45_report.json').read_text())['candidate_demand_scale']
def command(name):
    q=np.zeros(SHAPE);stop=np.full((7,7),1.25);gf=np.zeros((7,7));seal=np.zeros(7,bool)
    j,k=np.indices((7,7))
    if name in ('approach','hold'):
        q[...,0]=.86;q[...,1]=np.log(.92+.025*((j+2*k)%7));q[...,2]=np.log(.84+.055*((2*j+k)%7))
        stop=.36+.045*((j+k)%7);gf=180+45*((2*j+k)%7)
        # One free digit per foot independently follows a position command.
        mask=k==j;stop[mask]=1.25;gf[mask]=0;q[...,0][mask]=.35+.07*j[mask]
        if name=='approach':gf[:]=0;q[...,0]=np.minimum(q[...,0],stop-.035)
    elif name=='release':q[...,0]=0
    elif name=='seal':
        q[...,0]=1;q[...,1]=np.log(1.02);q[...,2]=0;seal[:]=True
    else:raise ValueError(name)
    return q,stop,gf,seal
def capacity(oxygen):
    # Provisional hypoxia response, bounded; no empirical calibration.
    return np.clip((np.mean(oxygen.store/CAP,axis=-1)-.10)/.40,0.,1.)
def snapshot(s,o,m,stage,sol=None):
    entry=dict(time_s=s.t,stage=stage,q=s.q.tolist(),activation=s.act.tolist(),force_N=m['contact_N'].tolist(),
       tendon_mm=(1000*m['tendon_extension_m']).tolist(),mean_activation=m['mean_activation'].tolist(),
       external_kPa=(m['external_Pa']/1000).tolist(),oxygen=np.mean(o.store/CAP,axis=-1).tolist(),
       capacity=capacity(o).tolist(),motor_force_N=m['force_N'].tolist())
    if sol is not None:
        entry.update(flow_ml_s=(sol['flow'].sum(axis=-1)*1e6).tolist(),min_venous_area=np.array([f['branch_area'][1] for f in sol['feet']]).tolist(),fluid_residual=sol['max_kcl'])
    return entry

def run(dt=.01,interval=.5,initial_O2=.65):
    s=State.new();o=Oxygen.new(initial_O2);trace=[];stages=[]
    for name,dur in [('approach',3.),('hold',6.),('release',3.),('seal',6.)]:
        q,stop,gf,seal=command(name);blocks=round(dur/interval)
        for block in range(blocks):
            cap=capacity(o);num=max(1,round(interval/dt));h=interval/num
            # Mechanics alone for each block; all other organ states fixed.
            # Average activation & contact pressure for the next fluid stage.
            a_sum=np.zeros((7,7));p_sum=a_sum.copy()
            for _ in range(num):
                goal=sealing_command(q,s,seal)
                s.advance(goal,stop,gf,h,cap,seal=seal)
                m=s.observe(stop,cap);a_sum+=m['mean_activation'];p_sum+=m['external_Pa']
            a=a_sum/num;external=p_sum/num
            sol=solve_body(s.controls(),a,external=external)
            o.advance(np.maximum(sol['flow'],0),a,interval,dt=.02,demand_scale=DEMAND_SCALE)
            trace.append(snapshot(s,o,s.observe(stop,cap),name,sol))
        m=s.observe(stop,capacity(o));mask=gf>0
        stages.append(dict(stage=name,time_s=s.t,mean_contact_N=float(m['contact_N'].mean()),
           tracking_mae_N=float(abs(m['contact_N'][mask]-gf[mask]).mean()) if mask.any() else None,
           max_contact_N=float(m['contact_N'].max()),mean_closure=float(s.q[...,0].mean()),min_closure=float(s.q[...,0].min()),
           max_length_spread=float(np.max(np.ptp(np.exp(s.q[...,1]),axis=1))),sealed_feet=int(s.seal_latched.sum()),
           total_flow_ml_s=float(sol['flow'].sum()*1e6),mean_O2=float(np.mean(o.store/CAP)),
           max_tendon_extension_mm=float(1000*m['tendon_extension_m'].max()),min_muscle_length_m=float(m['muscle_length_m'].min())))
    return s,o,trace,stages
if __name__=='__main__':
    t=time.perf_counter();s,o,trace,stages=run()
    s.save('motor46_checkpoint.json');o.save('oxygen46_checkpoint.json')
    assert np.array_equal(State.restore('motor46_checkpoint.json').q,s.q)
    assert np.array_equal(Oxygen.restore('oxygen46_checkpoint.json').store,o.store)
    d=dict(stages=stages,max_KCL_m3_s=max(x['fluid_residual'] for x in trace),oxygen_ledger_residual_mol=o.residual(),
         active_mechanical_work_J=s.mechanical_work_J,damping_dissipation_J=s.dissipated_lower_bound_J,
         peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,elapsed_s=time.perf_counter()-t,
         scope='Partitioned model; 0.5 s sample-and-hold vascular updates; no inertial organ-body coupling')
    Path('simulation46_report.json').write_text(json.dumps(d,indent=2));Path('trace46.json').write_text(json.dumps(trace,separators=(',',':')))
    print(json.dumps(d,indent=2))
