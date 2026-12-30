"""One-step lagged contact traction in the radial vein."""
import json
from pathlib import Path
import numpy as np
from compression64 import simulate
from reaction64 import response

# At fixed flattening, both local width and penetration are affine
# in radius. Their product integrates to a quadratic on a fixed mask.
grid=np.linspace(.35,.4,201)
forces=np.array([[response(r,e)[0] for e in grid] for r in (5,10,15)])

def support(r,e):
    if e<=.35:
        return 0.
    x=(r-10)/5
    a,b,c=(np.interp(e,grid,f) for f in forces)
    force=b+x*((c-a)+x*(a+c-2*b))/2
    return max(0.,force)/400  # assumed load footprint in mm², mN/mm² = kPa

def run():
    for r in (6,9,12,16):
        for e in np.linspace(.35,.4,38):
            assert abs(400*support(r,e)-response(r,e)[0])<.003
    cases=[]
    for load in (.75,1.5,2.):
        ref,baseline,_=simulate(load,contact=True)
        a,stats,_=simulate(load,contact=True,reaction=support)
        if load==.75:
            assert np.array_equal(a,ref)
        else:
            fine,metrics,_=simulate(load,1200,contact=True,reaction=support)
            if load==2.:
                for n in (600,1200,2400):
                    u,v,_=simulate(load,n,contact=True)
                    w,y,_=simulate(load,n,contact=True,reaction=support)
                    print("DELTA",n,y[1]-v[1],1000*(w[:,5]-u[:,5]).mean())
            assert abs(metrics[1]/stats[1]-1)<.01
            assert abs(max(fine[:,7])-max(a[:,7]))<.001
            assert max(a[:,7])<max(ref[:,7]) and not np.array_equal(a[:,5],ref[:,5])
        assert a[-1,7]<1e-5
        rows=np.column_stack([a[:,1],a[:,3],a[:,7],1000*a[:,5],1000*ref[:,5]])[::6].round(7).tolist()
        for row in rows:
            row.extend(np.round(response(*row[1:3]),7).tolist())
        print('RESULT',load,baseline[1],stats[1],max(row[5] for row in rows))
        cases.append([rows,stats[1],baseline[1]])
    return cases

if __name__=='__main__':
    Path('feedback64.json').write_text(json.dumps(run(),separators=(',',':')))
