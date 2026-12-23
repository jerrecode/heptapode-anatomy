"""Generate self-contained, no-network anatomy viewer from the model."""
import json,re
from pathlib import Path
import numpy as np
import anatomy44 as a
import digit44 as d
import foot43 as f
ROOT=Path(__file__).parent

def group(n,m):
    n=n.lower();m=m.lower()
    if 'ink' in n or 'pigment gland' in n:return 'Ink'
    if any(x in n for x in ('eye','retina','lens','ear','auditory','olfactory','taste','pheromone','infrared')):return 'Sensory'
    if any(x in n for x in ('oscillator','resonator','vocal','acoustic','tensioner','tension tendon','swell','valve')):return 'Vocal'
    if 'brain' in m or 'nerve' in m or 'cognitive' in n:return 'Neural'
    if 'blood' in m or 'arterial' in m or 'venous' in m or any(x in n for x in ('artery','vein','bloodcap','pump')):return 'Circulation'
    if any(x in n for x in ('airway','aircap','exchange','bellows')):return 'Respiratory'
    if 'hydraulic' in m or 'hydraulic' in n:return 'Hydraulic'
    if any(x in n for x in ('digestive','esophagus','stomach','intestine')):return 'Digestive'
    if any(x in n for x in ('filter','ureter','gonad','immune','endocrine')):return 'Other organs'
    if m in ('bone','marrow','cartilage'):return 'Skeleton'
    return 'Muscles'
def encode():
    a.configure();b=a.b
    rows=[]
    for p in b.P:
        n=p['name'];m=b.M[p['mat']];g=group(n,m['name'])
        vals=p['c']+p['r'] if p['kind']=='ell' else p['a']+p['b']+[p['r']]
        rows.append([n,g,m['color'],p['kind'][0],*[round(float(x),6) for x in vals]])
    return dict(primitives=rows,z=b.Z,rx=b.RX,ry=b.RY,foot_colors=d.COLORS.tolist(),foot_materials=d.NAMES,
        perfusion=json.loads((ROOT/'perfusion44_report.json').read_text()),assembly=json.loads((ROOT/'assembly44_report.json').read_text()))
def main():
    data=json.dumps(encode(),separators=(',',':'))
    out=(ROOT/'viewer44.html');out.write_text((ROOT/'viewer44.template.html').read_text().replace('__MODEL_DATA__',data))
    print(out.name,out.stat().st_size)
if __name__=='__main__':main()
