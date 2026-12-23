"""Sample actual duct center and exterior against raw protected anatomy."""
import numpy as np,json
from pathlib import Path
import hybrid as h

def raw_conflicts(pts,objects):
    b=h.b;bad=np.zeros(len(pts),bool);names={}
    for p in objects:
        if p['kind']=='ell':a=np.array(p['c']);d=np.array(p['r']);lo=a-d;hi=a+d
        else:lo=np.minimum(p['a'],p['b'])-p['r'];hi=np.maximum(p['a'],p['b'])+p['r']
        ix=np.flatnonzero(np.all((pts>=lo)&(pts<=hi),axis=1))
        if not len(ix):continue
        q=pts[ix]
        hit=np.sum(((q-p['c'])/p['r'])**2,axis=1)<=1 if p['kind']=='ell' else b.segment_distance(*q.T,p['a'],p['b'])<=p['r']
        if hit.any():bad[ix[hit]]=True;names[p['name']]=int(hit.sum())
    return dict(samples=len(pts),conflicts=int(bad.sum()),names=names)

def main():
    b=h.b
    protected=[o for o in b.P if 'ink' not in o['name'] and o['name']!='central pigment gland' and o['mat'] in [b.I[n] for n in ('bone','cartilage','marrow','digestive wall','digestive contents','nerve','blood','hydraulic fluid')]]
    rows=[]
    for j,path in enumerate(h.paths):
        arr=[]
        for a,c in zip(path,path[1:]):
            e=c-a;unit=e/np.linalg.norm(e);u=np.cross(unit,[0,0,1] if abs(unit[2])<.9 else [1,0,0]);u/=np.linalg.norm(u);v=np.cross(unit,u)
            th=np.arange(12)*np.pi/6;offset=np.vstack(([0,0,0],.009*(np.cos(th)[:,None]*u+np.sin(th)[:,None]*v)))
            arr.extend((np.linspace(a,c,max(2,int(np.linalg.norm(e)/.003)+1))[:,None,:]+offset).reshape(-1,3))
        pts=np.array(arr);rows.append(dict(foot=j,**raw_conflicts(pts,protected)))
    # Chamber interior samples, excluding ink and soft connective fillers.
    rng=np.random.default_rng(42);u=rng.normal(size=(50000,3));u=u/np.linalg.norm(u,axis=1)[:,None]*rng.uniform(0,1,(50000,1))**(1/3)
    all_organs=[o for o in b.P if 'ink' not in o['name'] and o['name']!='central pigment gland']
    chambers=[dict(name=name,**raw_conflicts(np.asarray(c)+u*r,all_organs)) for name,c,r in [('storage',h.STORAGE,h.STORAGE_RADII),('gland',h.GLAND,(.04,.04,.04))]]
    assert not any(x['conflicts'] for x in rows+chambers)
    report=dict(routes=rows,chambers=chambers,total_route_samples=sum(x['samples'] for x in rows),method='discrete surface and centerline samples, not continuous CSG clearance')
    Path(__file__).with_name('routes43_report.json').write_text(json.dumps(report,indent=2));print(report)
if __name__=='__main__':main()
