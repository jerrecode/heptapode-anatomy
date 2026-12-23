"""Reconcile inherited flags against newly composed material field and maintain
issue ledger with explicit acceptance criteria; no issue silently retired."""
import json
from pathlib import Path
import numpy as np
from whole47 import Organism
import network
def audit():
    org=Organism()
    class Adapter:
        P=org.b.before47
        @staticmethod
        def sample(x,y,z):
            a=org.sample(x,y,z)[0]
            # New plantar arterial/venous contents are still blood for the
            # old cross-audit; keep other tissue IDs distinct.
            return np.where(np.isin(a,[org.map[16],org.map[18]]),org.b.I['blood'],a)
    current=network.cross_audit(Adapter,details=True)
    prev=json.loads(Path('vascular44_report.json').read_text())['after']['affected']
    retained={p['name'] for p in org.b.before47};bad={q['name']:q for q in current['affected']};old={q['name'] for q in prev}
    rows=[]
    for q in prev:
        n=q['name']
        if n not in retained:
            state='superseded by V47 respiratory/voice atlas' if 'airway' in n or 'acoustic' in n else 'superseded by V45 plantar assembly'
        elif n in bad:state='open: sampled conflict'
        else:state='clear in this sampled check'
        rows.append(dict(name=n,previous_bad_samples=q['bad_samples'],current_bad_samples=bad.get(n,{}).get('bad_samples',0),status=state))
    report=dict(previous_54_flags=rows,current=current,newly_flagged=[q for q in current['affected'] if q['name'] not in old],scope='retained V44 conduit cross-section test on composed V47 query; replaced structures tested separately; material priority may mask overlaps')
    Path('legacy47_report.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in current.items() if k!='affected'});print('new flags',len(report['newly_flagged']))
if __name__=='__main__':audit()
