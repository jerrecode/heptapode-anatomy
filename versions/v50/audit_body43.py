"""Audit current legacy body separately from new local foot geometry."""
import time,json,pathlib
import numpy as np
import engine,base
rng=np.random.default_rng(42);pts=rng.uniform([-3.2,-3.2,-.1],[3.2,3.2,10.1],(10000,3))
def agreement():
    a=time.perf_counter();r=base.sample(*pts.T);b=time.perf_counter();s=engine.sample(*pts.T);c=time.perf_counter()
    return dict(disagreement=int(np.count_nonzero(r!=s)),reference_s=b-a,accelerated_s=c-b)
def main():
    before=agreement()
    import foot
    after_foot=agreement()
    import hybrid,network
    after_hybrid=agreement()
    conduit=network.cross_audit(engine,details=True)
    import integrated
    after_integrated=agreement()
    rows=dict(initial=before,after_foot=after_foot,after_hybrid=after_hybrid,after_integrated=after_integrated)
    assert all(x['disagreement']==0 for x in rows.values())
    result=dict(query_points=len(pts),agreement=rows,conduits=conduit,
       scope='Inherited body, before new V43 foot attachment; material priority can hide overlaps.')
    pathlib.Path(__file__).with_name('whole_anatomy_audit.json').write_text(json.dumps(result,indent=2))
    print({k:v for k,v in conduit.items() if k!='affected'})
if __name__=='__main__':main()
