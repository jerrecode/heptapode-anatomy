"""Steady hydraulic and time-dependent oxygen model for all 49 appendages.
All units SI; parameters are explicitly provisional and model-specific.
"""
import numpy as np
from digit44 import ART_R,VEI_R
from foot43 import L,R,VOLUME
N=8
MU=.004 # assumed Pa s
O2_IN=6.0 # assumed mol/m3, not fitted
O2_STORE=.25 # mol/m3 tissue
BASE_DEMAND=.003 # mol/(m3 s), provisional
PS_DENSITY=.010 # exchange capacity, m3/(m3 tissue s), provisional
SHUNT_R=2e10 # nominal capillary bed resistance per sector, Pa s/m3

def ellipse_resistance(length,r,flatten=1.,stretch=1.,mu=MU):
    # Ellipse semi-axes after reciprocal flattening and incompressible stretch.
    a=r*flatten/np.sqrt(stretch);b=r/flatten/np.sqrt(stretch)
    return 4*mu*(length*stretch)*(a*a+b*b)/(np.pi*a**3*b**3)

def segment_volumes():
    t=np.linspace(0,1,N+1)
    primitive=lambda x:x-.65*x*x+.65**2*x**3/3
    return np.pi*R**2*L*np.diff(primitive(t))

def ladder(stretch=1.,flatten=1.,activation=0.,head=13000.):
    """Two tapered axial vessels and eight distributed exchange shunts."""
    if not (np.isfinite([stretch,flatten,activation,head]).all() and .7<=stretch<=1.4 and .75<=flatten<=1.3 and 0<=activation<=1 and head>=0):raise ValueError('state')
    t=(np.arange(N)+.5)/N;radius=R*(1-.65*t)
    aa=ellipse_resistance(L/N,radius*ART_R,flatten,stretch)
    vv=ellipse_resistance(L/N,radius*VEI_R,flatten,stretch)
    # Vasodilation with activation; shunts are lumped tissue beds.
    sh=SHUNT_R/(1+2*activation)*np.mean(segment_volumes())/segment_volumes()
    A=np.zeros((2*N,2*N));rhs=np.zeros(2*N)
    def edge(i,j,G,p=0.):
        A[i,i]+=G
        if j is None:rhs[i]+=G*p
        else:A[j,j]+=G;A[i,j]-=G;A[j,i]-=G
    for i in range(N):
        edge(i,i-1 if i else None,1/aa[i],head)
        edge(N+i,N+i-1 if i else None,1/vv[i],0.)
        edge(i,N+i,1/sh[i])
    p=np.linalg.solve(A,rhs)
    q=(p[:N]-p[N:])/sh
    qa=(np.r_[head,p[:N-1]]-p[:N])/aa
    qv=(p[N:]-np.r_[0.,p[N:-1]])/vv
    residual=np.r_[qa-np.r_[qa[1:],0]-q,qv-np.r_[qv[1:],0]-q]
    return dict(arterial_Pa=p[:N],venous_Pa=p[N:],flow=q,arterial_flow=qa,venous_flow=qv,
       inlet_flow=qa[0],return_flow=qv[0],residual=float(np.max(abs(residual))),
       segment_volume_m3=segment_volumes())

def leg_resistance():
    # Match the V44 tapered service tube dimensions in the older limb.
    from limb_frame44 import frame
    p,et,n,r=frame(0);path=p+r[:,None]*(.31*et+.53*n)
    length=np.linalg.norm(np.diff(path,axis=0),axis=-1)
    inner=.045*r[:-1]
    return float(np.sum(8*MU*length/(np.pi*inner**4)))

def solve(stretch=None,flatten=None,activation=None,pump_head=13000.):
    shape=(7,7)
    stretch=np.ones(shape) if stretch is None else np.asarray(stretch,float)
    flatten=np.ones(shape) if flatten is None else np.asarray(flatten,float)
    activation=np.zeros(shape) if activation is None else np.asarray(activation,float)
    if any(x.shape!=shape for x in (stretch,flatten,activation)) or not np.isfinite(pump_head) or pump_head<0:raise ValueError('shape or pump')
    unit=[[ladder(stretch[j,k],flatten[j,k],activation[j,k],1.) for k in range(7)] for j in range(7)]
    g=np.array([[d['inlet_flow'] for d in row] for row in unit]);Rleg=leg_resistance()
    head=pump_head/(1+2*Rleg*g.sum(axis=1))
    flow=np.array([[x['flow']*head[j] for x in row] for j,row in enumerate(unit)])
    arterial=np.array([[x['arterial_Pa']*head[j] for x in row] for j,row in enumerate(unit)])
    venous=np.array([[x['venous_Pa']*head[j] for x in row] for j,row in enumerate(unit)])
    volume=segment_volumes()
    return dict(flow=flow,arterial_Pa=arterial,venous_Pa=venous,head_Pa=head,
                root_flow=flow.sum(axis=(1,2)),volume=volume,leg_resistance=Rleg,
                max_pressure_equation_residual_Pa=float(np.max(abs(head+2*Rleg*flow.sum(axis=(1,2))-pump_head))),
                max_KCL_m3_s=max(x['residual']*head[j] for j,row in enumerate(unit) for x in row))

def oxygen(state,activation,duration=15.,dt=.02,initial_fraction=.65):
    """Conservative tissue oxygen-store transport with limited exchange."""
    if not(0<dt<=.1 and dt<=duration<=120 and 0<=initial_fraction<=1):raise ValueError('time/state')
    flow=np.asarray(state['flow']);activation=np.asarray(activation,float)
    if flow.shape!=(7,7,N) or activation.shape!=(7,7) or np.any(flow<0) or np.any((activation<0)|(activation>1)):raise ValueError('shape/state')
    v=segment_volumes();cap=v*O2_STORE;store=np.broadcast_to(cap*initial_fraction,flow.shape).copy()
    demand=BASE_DEMAND*(1+4*activation[...,None])*v
    ps=PS_DENSITY*v
    initial=float(store.sum());arrival=used=returned=0.;trace=[]
    for i in range(round(duration/dt)):
        incoming=flow*O2_IN*dt
        extract=incoming*(-np.expm1(-ps/np.maximum(flow,1e-30)))*(1-store/cap)
        extract=np.minimum(extract,cap-store);extract=np.maximum(extract,0.)
        consume=np.minimum(demand*dt,store+extract)
        store+=extract-consume
        arrival+=incoming.sum();returned+=(incoming-extract).sum();used+=consume.sum()
        if i%max(1,round(.2/dt))==0:trace.append([i*dt,*np.mean(store/cap,axis=(1,2))])
    return dict(store_fraction=store/cap,demand_mol_s=demand,used_mol=used,
       delivered_mol=arrival,returned_mol=returned,balance_error_mol=initial+arrival-returned-used-store.sum(),
       trace=np.array(trace))

if __name__=='__main__':
    import json,resource,time
    from pathlib import Path
    t=time.perf_counter();a=np.zeros((7,7));a[0]=1.;a[3,4]=.8
    s=solve(activation=a);o=oxygen(s,a)
    assert s['max_KCL_m3_s']<1e-12 and s['max_pressure_equation_residual_Pa']<1e-8
    assert np.min(s['flow'])>=0 and abs(o['balance_error_mol'])<1e-8
    assert np.all((o['store_fraction']>=0)&(o['store_fraction']<=1))
    s0=solve(pump_head=0);assert np.all(s0['flow']==0)
    z=oxygen(s0,a,duration=10);assert np.max(z['store_fraction'])<.65
    d=oxygen(s,a,dt=.01);assert np.max(abs(d['store_fraction']-o['store_fraction']))<.005
    r=dict(exchange_regions=7*7*N,limb_flow_ml_s=(s['root_flow']*1e6).tolist(),head_Pa=s['head_Pa'].tolist(),
       min_oxygen_store_fraction=float(o['store_fraction'].min()),max_oxygen_store_fraction=float(o['store_fraction'].max()),
       fluid_KCL_m3_s=s['max_KCL_m3_s'],pressure_residual_Pa=s['max_pressure_equation_residual_Pa'],
       oxygen_balance_error_mol=float(o['balance_error_mol']),step_halving_store_difference=float(np.max(abs(d['store_fraction']-o['store_fraction']))),
       total_volume_L=float(segment_volumes().sum()*49*1000),time_s=time.perf_counter()-t,peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
       trace=o['trace'].tolist())
    Path(__file__).with_name('perfusion44_report.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k!='trace'})
