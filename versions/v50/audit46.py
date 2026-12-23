"""Audit actual motor-produced endpoint pose routes against V45 hub."""
import json,numpy as np
from pathlib import Path
from foot43 import Control,Digit
from vascular45 import routes,geometric_audit
from hub45 import material
def main():
    tr=json.loads(Path('trace46.json').read_text())
    rows=[];stats={}
    for name in ('approach','hold','release','seal'):
        rec=[x for x in tr if x['stage']==name][-1]
        for j,q in enumerate(rec['q']):
            cs=[Control(float(c),float(np.exp(s)),float(np.exp(f))) for c,s,f in q]
            a=geometric_audit(routes(j,cs),hub_fn=material)
            rows.append(dict(stage=name,foot=j,**{k:a[k] for k in ('samples','rigid','ink','outside_legacy_hub','cross_network')}))
    for k in ('samples','rigid','ink','outside_legacy_hub','cross_network'):stats[k]=sum(x[k] for x in rows)
    out=dict(foot_stage_configurations=len(rows),**stats,details=rows,
             scope='28 actual motor end-stage foot poses; sampled flat fixed-hub conditions, no dynamic tissue collision guarantee.')
    Path('audit46_report.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items() if k!='details'})
if __name__=='__main__':main()
