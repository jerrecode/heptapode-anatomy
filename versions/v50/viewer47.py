"""Generate compact offline whole-body organ explorer from actual model data."""
import json,base64,numpy as np
from pathlib import Path
from whole47 import Organism
from digit44 import Digit
from limb_frame44 import frame
from foot43 import Control
def main():
    org=Organism();a=org.atlas;b=org.b
    systems=['digestive','respiratory','vocal','circulation','neural','sensory','ink','hydraulic','excretory','reproductive','support']
    from export47 import classify
    shapes=[]
    for p in a.items:
        # Keep each named wall, tissue, lumen; view can switch to fluid-only.
        q={k:v for k,v in p.items() if k not in ('material',)};q['color']=b.M[b.I[p['material']]]['color'];q['material']=p['material'];shapes.append(q)
    # Legacy data, render principal paths/compartments by system, omit repetitive
    # fine support and skin (shown by the outline). Actual geometry not rescaled.
    for p in b.before47:
        s=classify(p)
        if s=='support and tissue' or (p['kind']=='tube' and p['name'].endswith('.wall')):continue
        if p['kind']=='ell':q=dict(name=p['name'],system=s,kind='ell',c=p['c'],r=p['r'])
        else:q=dict(name=p['name'],system=s,kind='path',q=[p['a'],p['b']],r=p['r'])
        q['color']=b.M[p['mat']]['color'];q['material']=b.M[p['mat']]['name'];shapes.append(q)
    outline=[]
    z=np.linspace(2.7,10.06,22);rx,ry=b.radii(z);th=np.arange(25)*2*np.pi/24
    for h,x,y in zip(z,rx,ry):outline.append(np.column_stack((x*np.cos(th),y*np.sin(th),np.full(len(th),h))).tolist())
    for k in range(8):
        t=k*np.pi/4;outline.append(np.column_stack((rx*np.cos(t),ry*np.sin(t),z)).tolist())
    limbs=[]
    for j in range(7):
        p,et,n,r=frame(j);limbs.append(dict(q=p.tolist(),radius=r.tolist()))
    trace=json.loads(Path('trace46.json').read_text())
    frames=[]
    for idx in [5,17,23,35]:
        row=trace[idx];feet=[]
        for j in range(7):
            ds=[]
            for k in range(7):
                x=row['q'][j][k];d=Digit(k,Control(x[0],float(np.exp(x[1])),float(np.exp(x[2]))),origin=org.centers[j]);s=np.linspace(0,1,13);q=d.from_area(s,np.zeros_like(s),np.zeros_like(s));ds.append(dict(q=q.tolist(),force=row['force_N'][j][k],oxygen=row['oxygen'][j][k]))
            feet.append(ds)
        frames.append(dict(stage=row['stage'],time_s=row['time_s'],feet=feet))
    phys=json.loads(Path('physiology47_trace.json').read_text())
    voice=json.loads(Path('voice47_report.json').read_text())
    data=dict(shapes=shapes,outline=outline,limbs=limbs,foot_centers=org.centers.tolist(),frames=frames,phys=phys,voice=voice,base64wav=base64.b64encode(Path('voice47.wav').read_bytes()).decode(),gut_names=json.loads(Path('physiology47_report.json').read_text())['gut']['names'])
    template=Path('viewer47.template.html').read_text();Path('viewer47.html').write_text(template.replace('/*DATA*/',json.dumps(data,separators=(',',':'))))
    print(len(shapes),len(frames),Path('viewer47.html').stat().st_size)
if __name__=='__main__':main()
