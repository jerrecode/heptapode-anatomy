"""Numerical verification, regression checks and bounded benchmark for V43."""
import json, time, resource, sys, pathlib,struct
import numpy as np
import foot43 as f
from control43 import State
ROOT=pathlib.Path(__file__).resolve().parent

def point_set(rng,n):
    t=rng.uniform(.02,.98,n);a=rng.uniform(0,2*np.pi,n);r=f.R*(1-.65*t)*np.sqrt(rng.uniform(.02,.98,n))
    return np.stack((f.L*t,r*np.cos(a),r*np.sin(a)),axis=-1)

def verify_geometry():
    rng=np.random.default_rng(42);p=point_set(rng,1500);I=np.eye(3);inv=det=0.;clearance=1.;ground=1.;max_contact_error=0.;tested=0
    for c in np.linspace(0,1,13):
      for s in [.7,1.,1.4]:
       for fl in [.75,1.3]:
        d=f.Digit(2,f.Control(float(c),s,fl),f.uneven)
        v=d.forward(p);inv=max(inv,float(np.abs(d.inverse(v)-p).max()))
        # finite differences of the analytic map; avoid measure-zero corners
        # and terrain shear clamp boundaries via a small step.
        h=1e-7;J=np.stack([(d.forward(p+I[j]*h)-d.forward(p-I[j]*h))/(2*h) for j in range(3)],axis=-1)
        err=np.abs(np.linalg.det(J)-1);det=max(det,float(err.max()))
        surf=d.surface(41,160);x=surf[...,0]*d.ca+surf[...,1]*d.sa;y=-surf[...,0]*d.sa+surf[...,1]*d.ca
        clearance=min(clearance,float((x*f.TA-abs(y)).min()))
        if c==0:
            relative=surf[...,2]-f.uneven(surf[...,0],surf[...,1]);ground=min(ground,float(relative.min()))
            # Surface bottom is exactly terrain at each y, not only centerline.
            t=np.linspace(0,1,31);a=np.linspace(np.pi/2,3*np.pi/2,31);T,A=np.meshgrid(t,a);rr=f.R*(1-.65*T)
            ref=np.stack((T*f.L,rr*np.cos(A),rr*np.sin(A)),axis=-1);q=d.forward(ref)
            max_contact_error=max(max_contact_error,float(abs(q[...,2]-f.uneven(q[...,0],q[...,1])).max()))
        tested+=len(p)
    assert inv<1e-10 and det<.002 and clearance>-1e-8 and ground>-1e-10 and max_contact_error<1e-8,(inv,det,clearance,ground,max_contact_error)
    # Check sealed volume ownership at dense interior disk points away from
    # shared mathematical boundaries, including multiple axial stations.
    foot=f.Foot([f.Control(1)]*7)
    a=rng.uniform(0,2*np.pi,100000);t=rng.uniform(.001,.999,len(a));r=np.sqrt(rng.uniform(1e-6,.999,len(a)))*np.sqrt(7)*f.R*(1-.65*t)
    # closed base z=.07, exact radial sector tiling, extending distally
    p=np.stack((r*np.cos(a),r*np.sin(a),.07-f.L*t),axis=-1)
    _,owner,hits=foot.material(p);assert np.all(owner>0) and np.all(hits==1)
    # Compare branch-cut ownership with full brute force and time both paths.
    pts=rng.uniform([-1.3,-1.3,-.85],[1.3,1.3,.96],(100000,3));bench=[]
    for c in [0,.5,1.]:
        u=f.Foot([f.Control(c)]*7);times=[]
        for _ in range(3):
            a=time.perf_counter();brute=u.material_bruteforce(pts);b=time.perf_counter();fast=u.material(pts);e=time.perf_counter()
            assert all(np.array_equal(x,y) for x,y in zip(brute,fast));times.append((b-a,e-b))
        slow,fast=np.median(times,axis=0);bench.append(dict(closure=c,reference_s=float(slow),optimized_s=float(fast),speedup=float(slow/fast),query_points=len(pts)))
    # Control commands are isolated for each of the 49 digits.
    s=State();cmd=s.state.copy();cmd[5,3]=[.8,.7,.2];s.step(.1,cmd)
    changed=np.any(abs(s.state-np.array([0,.5,.5]))>1e-12,axis=-1);assert changed.sum()==1 and changed[5,3]
    assert len(s.feet())==7 and sum(len(g.digits) for g in s.feet())==49
    assert f.Digit(0,f.Control(1)).from_area(1,.5,.5)[2]<f.Digit(0,f.Control(1)).from_area(0,.5,.5)[2]
    try:s.feet(origins=np.zeros((7,2)),strict_layout=True)
    except ValueError:pass
    else:raise AssertionError('overlap guard failed')
    # A fully closed bundle cannot have unequal lengths.
    try:f.Foot([f.Control(1,1)]*6+[f.Control(1,1.2)])
    except ValueError:pass
    else:raise AssertionError('unequal closed lengths accepted')
    for invalid in [(-.1,1,1),(1,0,1),(0,1,np.nan)]:
        try:f.Control(*invalid)
        except ValueError:pass
        else:raise AssertionError('invalid control accepted')
    # Disjoint angular territories guarantee separation only within a foot.
    # Report conservative bounding-circle screens for adjacent feet.
    nominal=f.Foot([f.Control(0,1,.82)]*7);extended=f.Foot([f.Control(0,1.4,.75)]*7)
    def radius(foot):return float(max(np.linalg.norm(d.surface()[...,:2],axis=-1).max() for d in foot.digits))
    gap=2*2.67*np.sin(np.pi/7)
    return dict(sampled_material_points=tested,max_inverse_error_m=inv,max_finite_difference_det_error=det,
      minimum_wedge_clearance_m=clearance,minimum_spread_ground_clearance_m=ground,max_sole_contact_error_m=max_contact_error,
      sealed_occupancy_points=len(p),sealed_unoccupied=int((owner==0).sum()),sealed_overlapping_interior=int((hits>1).sum()),
      digit_volume_L=f.VOLUME*1000,closed_root_diameter_m=2*np.sqrt(7)*f.R,closed_tip_diameter_m=2*np.sqrt(7)*f.R*.35,
      nominal_spread_diameter_m=2*radius(nominal),extended_spread_diameter_m=2*radius(extended),adjacent_center_distance_m=float(gap),
      nominal_conservative_foot_gap_m=float(gap-2*radius(nominal)),extended_conservative_foot_gap_m=float(gap-2*radius(extended)),
      independent_digits=49,benchmarks=bench)

def verify_loads():
    rows=[]
    for kw in [{},dict(com=(.7,.3)),dict(enabled=[0,1,1,1,1,1,1]),dict(height=[.002,0,0,-.001,0,0,0])]:
        l,r=f.static_loads(**kw);assert max(abs(r))<1e-6;assert np.min(l)>=0;rows.append(dict(loads_N=l.tolist(),max_residual=float(max(abs(r)))))
    cases=[f.support(x) for x in [0,7000,12250,24500,49000,98000]]
    for x in cases:assert abs(x['ring_N']+x['core_N']-x['load_N'])<1e-8
    zero=f.ink(np.full(7,7000),np.zeros(7));assert sum(zero['emitted_ml'])==0
    a=f.ink(np.full(7,7000),np.arange(7)/6);b=f.ink(np.full(7,7000),np.arange(7)/6,dt=.001)
    assert abs(a['balance_error_ml'])<1e-7 and np.all(np.diff(a['emitted_ml'])>=0)
    return dict(equilibria=rows,load_isolation=cases,ink=a,closed_emission_ml=sum(zero['emitted_ml']),step_halving_max_emission_ml=float(np.max(abs(np.array(a['emitted_ml'])-b['emitted_ml']))))

def glb_audit(path):
    data=path.read_bytes();magic,v,n=struct.unpack_from('<4sII',data)
    assert (magic,v,n)==(b'glTF',2,len(data))
    size,typ=struct.unpack_from('<II',data,12);assert typ==0x4e4f534a
    doc=json.loads(data[20:20+size]);bs,bt=struct.unpack_from('<II',data,20+size);assert bt==0x004e4942 and 28+size+bs==len(data)
    for x in doc.get('bufferViews',[]):assert x.get('byteOffset',0)+x['byteLength']<=bs
    for mesh in doc.get('meshes',[]):
        for p in mesh['primitives']:
            for key,idx in p['attributes'].items():assert idx<len(doc['accessors'])
            if 'indices' in p:
                acc=doc['accessors'][p['indices']];assert acc['count']%3==0 or p.get('mode',4)!=4
    return dict(file=path.name,bytes=len(data),meshes=len(doc['meshes']),nodes=len(doc.get('nodes',[])))

def main():
    t=time.perf_counter();r=dict(geometry=verify_geometry(),mechanics=verify_loads(),models=[glb_audit(p) for p in sorted((ROOT/'models43').glob('*.glb'))])
    import coupled
    q,_=coupled.run(duration=.07,a=np.arange(7)/6,b=0,external=np.arange(7)*40,g=0)
    norms=np.linalg.norm(q,axis=1);assert norms[0]==0 and np.all(np.diff(norms)>0);r['independent_leg_joint_norms']=norms.tolist()
    r['seconds']=time.perf_counter()-t;r['peak_RSS_MiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
    (ROOT/'verification43.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
if __name__=='__main__':main()
