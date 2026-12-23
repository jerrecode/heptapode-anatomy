"""Numerical verification, regression and optimization benchmark."""
import numpy as np,time,tempfile
import unittest
from pathlib import Path
from heptapod.mechanics.motor46 import (LO, HI, SHAPE, DAMP, State, evaluate, implicit_step, implicit_bisection, sealing_command)
from heptapod.physiology.simulate46 import command
from heptapod.physiology.vascular45 import solve_foot
from heptapod.anatomy.foot43 import Control,Foot
def verify():
    rng=np.random.default_rng(46)
    maxoracle=maxgrad=0.;energy_violation=0.;max_kkt=0.
    t0=time.perf_counter();count=0
    for i in range(120):
        q=rng.uniform(LO,HI,SHAPE);a=rng.random(SHAPE+(2,));cap=rng.uniform(.1,1,(7,7));stop=rng.uniform(.15,1.3,(7,7));dt=float(rng.uniform(.004,.045))
        x=implicit_step(q,a,cap,stop,dt);ref=implicit_bisection(q,a,cap,stop,dt)
        maxoracle=max(maxoracle,float(abs(x-ref).max()));assert np.max(abs(x-ref))<2e-7
        old=evaluate(q,a,cap,stop);new=evaluate(x,a,cap,stop)
        eps=1e-6
        for k in range(3):
            off=np.zeros_like(q);off[...,k]=eps
            g=(evaluate(q+off,a,cap,stop)['potential']-evaluate(q-off,a,cap,stop)['potential'])/(2*eps)
            maxgrad=max(maxgrad,float(np.max(abs(g+old['Q'][...,k]))))
        residual=DAMP*(x-q)/dt-new['Q'];projected=x-np.clip(x-residual/(DAMP/dt),LO,HI)
        max_kkt=max(max_kkt,float(abs(projected).max()))
        gap=float(np.max(new['potential']-old['potential']+np.sum(DAMP*(x-q)**2/dt,axis=-1)))
        energy_violation=max(energy_violation,gap)
        assert np.all(new['muscle_length']>0) and gap<1e-5 and (new['force']>=0).all()
        count+=np.prod(SHAPE)
    assert maxgrad<1e-4 and max_kkt<1e-7
    # Matched-workload performance benchmark with output agreement.
    q=rng.uniform(LO,HI,SHAPE);a=rng.random(SHAPE+(2,));cap=np.ones((7,7));stop=np.full((7,7),.5)
    times={}
    for fn in (implicit_bisection,implicit_step):
        tt=time.perf_counter()
        for i in range(160):fn(q,a,cap,stop,.01)
        times[fn.__name__]=time.perf_counter()-tt
    def mechanical(dt,capacity_value=1.):
        s=State.new();out=[]
        for name,dur in [('approach',3),('hold',6),('release',3),('seal',6)]:
            q,stop,gf,flags=command(name)
            for i in range(round(dur/dt)):s.advance(sealing_command(q,s,flags),stop,gf,dt,np.full((7,7),capacity_value),seal=flags)
            m=s.observe(stop);out.append((s.q.copy(),m['contact_N'].copy(),s.seal_latched.copy()))
        return s,out
    s,coarse=mechanical(.02);sf,fine=mechanical(.01)
    qerr=max(float(np.max(abs(x[0]-y[0]))) for x,y in zip(coarse,fine))
    ferr=max(float(np.max(abs(x[1]-y[1]))) for x,y in zip(coarse,fine))
    assert qerr<.025 and ferr<12,(qerr,ferr)
    q,st,gf,flags=command('hold')
    err=float(np.mean(abs(fine[1][1][gf>0]-gf[gf>0])))
    free_force=float(np.max(fine[1][1][gf==0]));assert err<6 and free_force==0
    assert np.max(fine[2][1])==0 and fine[2][0][...,0].max()<.03
    assert sf.seal_latched.all() and np.all(sf.q[...,0]==1) and np.ptp(sf.q[...,1],axis=1).max()==0
    for row in sf.controls():Foot(row) # exact V43 closed geometry interface accepted
    # Independent actuation: only a single digit receives closure target.
    z=State.new();q=np.zeros(SHAPE);q[2,4,0]=.8
    for i in range(300):z.advance(q,np.full((7,7),1.25),np.zeros((7,7)),.01)
    others=z.q[...,0].copy();one=float(others[2,4]);others[2,4]=0
    assert one>.7 and np.max(others)<1e-7
    # Oxygen capacity sensitivity: near-hypoxia derates available tension.
    q=np.zeros(SHAPE);q[...,0]=.85;st=np.full((7,7),.40);gf=np.full((7,7),350.)
    response=[]
    for cap_value in (1.,.12):
        z=State.new()
        for i in range(400):z.advance(q,st,gf,.01,np.full((7,7),cap_value))
        response.append(float(z.observe(st)['contact_N'].mean()))
    assert response[0]>300 and response[1]<response[0]*.5
    # V45 scalar external pressure equals broadcast external vector; one
    # local increase changes the individual hydraulic branch.
    cs=[Control(.4,1,.9)]*7;ac=np.full(7,.5)
    r=solve_foot(cs,ac,external=2000.);rr=solve_foot(cs,ac,external=np.full(7,2000.))
    assert np.array_equal(r['flow'],rr['flow'])
    ext=np.full(7,2000.);ext[3]=15000
    r2=solve_foot(cs,ac,external=ext);assert r2['flow'][3].sum()<r['flow'][3].sum()
    # checkpoint round-trip and invalid inputs
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'state.json';sf.save(p);re=State.restore(p);assert np.array_equal(re.q,sf.q) and np.array_equal(re.seal_latched,sf.seal_latched)
    try:sf.advance(np.full(SHAPE,np.nan),st,gf)
    except ValueError:pass
    else:raise AssertionError('NaN accepted')
    result=dict(random_cases=120,coordinate_checks=int(count),max_newton_bisection_error=maxoracle,max_virtual_work_gradient_error_J=maxgrad,
      max_projected_residual=max_kkt,max_positive_fixed_activation_energy_violation_J=energy_violation,
      benchmark_s=times,speedup=times['implicit_bisection']/times['implicit_step'],
      mechanical_dt_halving_max_coordinate_difference=qerr,mechanical_dt_halving_max_force_difference_N=ferr,
      grip_MAE_N=err,free_digit_force_N=free_force,
      independent_selected_closure=one,max_other_closure=float(np.max(others)),sealed_feet=int(sf.seal_latched.sum()),exact_common_length=True,
      normal_capacity_grip_N=response[0],hypoxic_capacity_grip_N=response[1],max_vascular_KCL_m3_s=r2['kcl'],
      elapsed_s=time.perf_counter()-t0,
      scope='Numerical solver verification; energy test excludes ideal seal projection. Not biological validation.')
    return result

class InheritedMotorTests(unittest.TestCase):
    def test_v46_full_neuromuscular_oracle(self):
        stats=verify()
        self.assertEqual(stats["random_cases"],120)
        self.assertEqual(stats["coordinate_checks"],17640)
        self.assertEqual(stats["sealed_feet"],7)
        self.assertTrue(stats["exact_common_length"])
