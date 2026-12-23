"""Generate offline motor atlas with the actual staged trace and material tracks."""
from pathlib import Path
import numpy as np,json
from digit44 import Digit,COLORS,NAMES
from foot43 import Control,L,R
def main():
    raw=json.loads(Path('trace46.json').read_text());neural=json.loads(Path('neural46.json').read_text())
    # Compact trace only, preserve full original JSON separately.
    def rounded(x):return np.round(np.asarray(x),5).tolist()
    trace=[]
    for q in raw:
        trace.append({k:rounded(q[k]) if k not in ('stage','time_s') else (round(q[k],3) if k=='time_s' else q[k]) for k in ('stage','time_s','q','force_N','activation','tendon_mm','mean_activation','external_kPa','oxygen','capacity','motor_force_N','flow_ml_s','min_venous_area')})
    # Oracle points independent of renderer: physical Python coordinates.
    rng=np.random.default_rng(461);checks=[]
    for c,st,fl in [(0,1,.82),(.2,.72,1.27),(.51,1.38,.77),(.9,.95,1.1),(1,1,1)]:
        u=Control(c,st,fl);j=3;d=Digit(j,u)
        t=rng.uniform(.02,.98,20);a=rng.uniform(0,2*np.pi,20);r=R*(1-.65*t)*rng.uniform(.1,.94,20)
        p=np.stack((L*t,r*np.cos(a),r*np.sin(a)),-1)
        checks.append(dict(q=[c,np.log(st),np.log(fl)],j=j,p=p.tolist(),xyz=d.forward(p).tolist()))
    data=dict(trace=trace,tracks=neural['tracks'],receptors=neural['receptors'],colors=COLORS.tolist(),names=NAMES,checks=checks,
        targets=[[180+45*((2*j+k)%7) if j!=k else 0 for k in range(7)] for j in range(7)],report=json.loads(Path('simulation46_report.json').read_text()))
    out=Path('viewer46.html');out.write_text(Path('viewer46.template.html').read_text().replace('__DATA__',json.dumps(data,separators=(',',':'))))
    print(out.stat().st_size)
if __name__=='__main__':main()
