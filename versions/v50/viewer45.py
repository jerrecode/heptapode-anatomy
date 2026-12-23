"""Generate offline atlas using geometry and pressure outputs from Python solver."""
from pathlib import Path
import numpy as np,json
from vascular45 import routes,solve_foot,TA
from digit44 import Digit
from foot43 import Control
from hub45 import WIDTH, fractions
def main():
    poses=[('Spread',[Control(0,1,.82)]*7),('Quarter',[Control(.25,1,.82)]*7),
           ('Half closed',[Control(.5,1,.82)]*7),('Three-quarter',[Control(.75,1,.82)]*7),
           ('Sealed',[Control(1,1,.82)]*7),('Mixed',[Control(x,s,f) for x,s,f in zip([0,.15,.4,.65,.95,.25,.7],[1.2,1.1,.9,.8,1.15,.85,1.0],[.82,1,.9,1.2,1,.75,1.1])])]
    geom=[];cases={}
    def compact(x):return np.round(np.asarray(x),5).tolist()
    for i,(name,cs) in enumerate(poses):
        g=routes(0,cs)
        outlines=[compact(Digit(k,c).surface(17,24)) for k,c in enumerate(cs)]
        geom.append(dict(name=name,controls=[[c.closure,c.stretch,c.flatten] for c in cs],skin=outlines,
          networks=[{key:([compact(q) for q in v[key]] if key!='feed' else compact(v[key])) for key in ('ring','feed','branches','axial')} for v in g]))
        for ai,a in enumerate((0.,.5,1.)):
            for pi,external in enumerate((0.,7000.,15000.)):
                for blocked in (0,1):
                    s=solve_foot(cs,np.full(7,a),external=external,blocked_ring=(0,0) if blocked else None)
                    cases[f'{i}:{ai}:{pi}:{blocked}']=dict(ml_s=compact(s['branch_flow']*1e6),ring_kPa=compact(s['ring_Pa']/1000),root_kPa=compact(s['root_Pa']/1000),area=compact(s['branch_area']),total=float(s['flow'].sum()*1e6),ring_flow=compact(s['ring_flow']*1e6))
    result=dict(geom=geom,cases=cases,width=WIDTH,fractions=fractions(),oxygen=json.loads(Path('physiology45_report.json').read_text()))
    p=Path('viewer45.html');p.write_text(Path('viewer45.template.html').read_text().replace('__DATA__',json.dumps(result,separators=(',',':'))))
    Path('viewer45_cases.json').write_text(json.dumps({k:v for k,v in cases.items()},separators=(',',':')))
    print(p.stat().st_size,len(cases),'solved cases')
if __name__=='__main__':main()
