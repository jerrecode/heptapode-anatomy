"""Common pressure, fixed total inventory, 15% nominal throat."""
from feedback64 import simulate,support
from pinch64 import gap
from reaction64 import response
import numpy as np
import json
from pathlib import Path

x=(np.arange(512)+.5)/512
grid=np.linspace(0,.4,401)
areas=gap(x,grid[:,None]).sum(1)
areas/=areas[0]

def fill(e):
    return float(np.interp(e,grid,areas))

def local(a):
    return 15*np.interp(a[:,7],grid,areas)*(a[:,3]/15.05)**2

def run():
    assert fill(0)==1 and min(areas)>0 and max(np.diff(areas))<=0
    cases=[]
    for load in (.75,1.5,2.):
        a,s,T=simulate(load,contact=True,reaction=support,storage=fill)
        b,t,_=simulate(load,1200,contact=True,reaction=support,storage=fill)
        v=local(a)
        assert np.max(abs(v+85*(a[:,3]/15.05)**2-1000*a[:,6]))<1e-10
        print('CHECK',load,s[1],t[1],v.min(),local(b).min(),a[-1,7])
        assert abs(s[1]/t[1]-1)<.01 and abs(v.min()/local(b).min()-1)<.01
        assert a[-1,7]<.001
        rows=[]
        for r,m in zip(a[::6],v[::6]):
            rows.append(np.round([r[1],r[3],r[7],1000*r[5],0,*response(r[3],r[7]),m],7).tolist())
        cases.append([rows,s[1],0])
    Path('storage64.json').write_text(json.dumps(cases))
if __name__=='__main__':
    run()
