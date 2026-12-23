"""Regression and invariance checks for the V44 additions."""
import numpy as np,json
from pathlib import Path
import digit44 as d
import foot43 as f
import perfusion44 as p
def run():
    rng=np.random.default_rng(44);n=5000
    t=rng.uniform(.005,.995,n);a=rng.uniform(0,2*np.pi,n);r=f.R*(1-.65*t)*np.sqrt(rng.uniform(0,.995,n))
    pts=np.column_stack((t*f.L,r*np.cos(a),r*np.sin(a)));labels=d.reference_material(pts)
    maxerr=0.;mismatch=0;counts=[]
    for c in (0,.5,1):
        for st,fl in ((.7,.75),(1,1),(1.4,1.3)):
            digit=d.Digit(3,f.Control(c,st,fl),f.uneven,.9)
            x=digit.forward(pts)
            maxerr=max(maxerr,float(np.max(abs(digit.inverse(x)-pts))))
            m=int(np.count_nonzero(digit.material(x)!=labels));mismatch+=m;counts.append(dict(closure=c,stretch=st,flatten=fl,wrong=m))
    assert mismatch==0 and maxerr<1e-10
    for kind in ('longitudinal','transverse','oblique'):
        assert np.allclose(np.linalg.norm(d.fiber_direction(pts,kind),axis=-1),1)
    v=json.loads(Path('vascular44_report.json').read_text());a=json.loads(Path('assembly44_report.json').read_text())
    perf=json.loads(Path('perfusion44_report.json').read_text())
    assert v['before']['by_fluid']['blood']['affected_tubes']-v['after']['by_fluid']['blood']['affected_tubes']==168
    assert sum(x['bad_samples'] for x in v['raw_wall'])==0 and v['maximum_join_gap_m']==0.
    assert not (a['empty'] or a['ambiguous'] or sum(q['bad'] for q in a['feed_checks']))
    assert perf['exchange_regions']==392 and perf['fluid_KCL_m3_s']<1e-14 and perf['oxygen_balance_error_mol']<1e-12
    zero=p.solve(pump_head=0)
    assert np.max(abs(zero['flow']))==0
    r=dict(tissue_label_test_points=n*len(counts),label_mismatches=mismatch,max_roundtrip_error_m=maxerr,states=counts,
       repaired_artery_segments=168,raw_wall_samples=sum(x['samples'] for x in v['raw_wall']),remaining_preassembly_tube_conflicts=v['after']['affected_tubes'],
       perfusion_regions=perf['exchange_regions'],zero_pump_flow_check='pass',rest_assembly=a)
    Path('verification44.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
if __name__=='__main__':run()
