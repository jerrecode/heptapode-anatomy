"""Finite pose audit and minimum tested fixed collar corridor width."""
from functools import partial
from pathlib import Path
import numpy as np,json
import vascular45 as v
import hub45 as h
from foot43 import Control
def sweep():
    # Calibration and validation poses are separate; mixed cases use independent digits.
    train=[[Control(c,s,f)]*7 for c in (0.,.5,1.) for s,f in ((.7,.75),(1.,1.),(1.4,1.3))]
    train += [[Control(c,s,f)]*7 for c in (0.,.25,.5,.75,1.) for s,f in ((.7,1.3),(1.4,.75))]
    train += [[Control(c,1.4,.75)]*7 for c in (.025,.05,.075,.10,.125,.15,.20)]
    rng=np.random.default_rng(4501)
    validation=[[Control(float(rng.uniform()),float(rng.uniform(.7,1.4)),float(rng.uniform(.75,1.3))) for _ in range(7)] for i in range(12)]
    def runs(poses,width):
        rr=[]
        for pose in poses:
            a=v.geometric_audit(v.routes(0,pose),hub_fn=partial(h.material,width=width))
            rr.append({k:a[k] for k in ('samples','rigid','ink','outside_legacy_hub','cross_network')})
        return {k:sum(r[k] for r in rr) for k in rr[0]}
    baseline=runs(train,0)
    # Tune with progressive widths, choose smallest sampled zero-rigid design if available.
    trial=[]
    for w in (.032,.036,.038,.042,.046):
        a=runs(train,w);trial.append(dict(width_m=w,**a))
        if a['rigid']==0:break
    chosen=trial[-1]['width_m']
    val=runs(validation,h.WIDTH);installed=runs(train,h.WIDTH)
    out=dict(training_poses=len(train),heldout_mixed_poses=len(validation),baseline=baseline,optimization=trial,minimum_tested_width_m=chosen,installed_width_m=h.WIDTH,installed_training=installed,validation=val,
             fractions=h.fractions(h.WIDTH),support_estimates=[h.support_estimate(f,h.WIDTH) for f in (7000,14000,49000,98000)],scope='Baseline uses dorsal cuff with zero-width radial passages. Sampled outer-wall contacts on two fixed-coordinate candidate networks; exterior samples are reported, not assumed contained; same-network collisions not tested; no anatomical packing certification.')
    Path('sweep45_report.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':sweep()
