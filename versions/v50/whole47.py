"""One queryable composite anatomy; V47 organs + V45 hubs + V46 digit state.
Static primary limb roots; sequential subsystem simulation, not simultaneous FEM.
"""
import numpy as np,json
from pathlib import Path
import organs47 as organs
import anatomy45 as local
import foot43 as f
from fibers46 import tracks
class Organism:
    def __init__(self,controls=None,loads=None):
        self.atlas=organs.configure();self.b=organs.b;self.engine=organs.old.engine
        self.map=organs.old.MAP
        controls=[[f.Control(0,1,.82)]*7 for j in range(7)] if controls is None else controls
        loads=np.full(7,7000.) if loads is None else np.asarray(loads,float)
        if len(controls)!=7 or any(len(row)!=7 for row in controls) or loads.shape!=(7,):raise ValueError('7x7 digit controls & 7 loads')
        self.controls=controls;self.loads=loads
        self.centers=np.array(organs.old.h.f.centers)[:,:2]
        self.feet=[local.FootAssembly(row,loads[j],j) for j,row in enumerate(controls)]
        self.hard=np.array([self.b.I[n] for n in ('bone','marrow','cartilage','nerve','arterial wall','venous wall','blood','hydraulic wall','hydraulic fluid')])
        self.feeds=[sorted([p for p in self.b.P if p['kind']=='tube' and (p['name'].startswith(f'radial{j}.new plantar feed') or (p['name'].startswith(f'radial{j}.ink supply') and min(p['a'][2],p['b'][2])<.28))],key=lambda p:p['name'].endswith('.lumen')) for j in range(7)]
        self.ports=[]
        for x in self.atlas.openings:
            self.ports.append((x,np.array(x['inside']),np.array(x['point'])))
    @classmethod
    def from_trace(cls,frame=-1):
        trace=json.loads(Path('trace46.json').read_text())
        q=np.array(trace[frame]['q']);controls=[[f.Control(float(x[0]),float(np.exp(x[1])),float(np.exp(x[2]))) for x in row] for row in q]
        return cls(controls)
    def sample(self,x,y,z):
        x,y,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float),np.asarray(z,float));shape=x.shape
        pts=np.column_stack((x.ravel(),y.ravel(),z.ravel()));out=self.engine.sample(*pts.T).reshape(-1);owners=np.zeros(len(pts),np.uint8)
        # Exterior port override only inside the continuous mantle envelope.
        # Ports are open static reference-state lumens; no valve motion here.
        for port,a,b in self.ports:
            lo=np.minimum(a,b)-port['radius_m'];hi=np.maximum(a,b)+port['radius_m']
            ix=np.flatnonzero(np.all((pts>=lo)&(pts<=hi),axis=1))
            if not len(ix):continue
            pp=pts[ix];hit=(self.b.segment_distance(*pp.T,a,b)<=port['radius_m'])&(self.b.envelope(*pp.T)>=0)
            out[ix[hit]]=self.b.I['digestive contents' if port['system']=='digestive' else 'gas']
        for j,foot in enumerate(self.feet):
            c=self.centers[j];delta=pts[:,:2]-c
            ids=np.flatnonzero((np.linalg.norm(delta,axis=1)<f.horizontal_bound(foot.foot)+.025)&(pts[:,2]<.28)&(pts[:,2]>-1.3))
            if not len(ids):continue
            pp=pts[ids];lp=pp-np.r_[c,0];m=foot.sample(lp);mapped=self.map[m]
            rr=np.linalg.norm(lp[:,:2],axis=1)
            # Old vertical canal is superseded by V44 elbow feed.
            inlet=(rr<=.013)&(lp[:,2]>.137)&(lp[:,2]<=.21)
            mapped[inlet & np.isin(m,[10,11])]=self.b.I['fascia']
            take=(m>0)&(~np.isin(out[ids],self.hard))
            out[ids[take]]=mapped[take];owners[ids[take]]=j+1
            # At the fixed vascular join, both blood representations mean
            # a perfused lumen; prioritize the new routed channels within the hub.
            for old_id,new_id in [(16,self.map[16]),(18,self.map[18])]:
                take=(m==old_id)&np.isin(out[ids],[self.b.I['blood'],self.b.I['arterial wall'],self.b.I['venous wall']])
                out[ids[take]]=new_id;owners[ids[take]]=j+1
            for p in self.feeds[j]:
                hit=self.b.segment_distance(*pp.T,p['a'],p['b'])<=p['r']
                take=hit&(m>0)&(~np.isin(out[ids],self.hard))&(~np.isin(m,[8,9,12,15,16,17,18]))
                out[ids[take]]=p['mat']
        return out.reshape(shape),owners.reshape(shape)
    def fiber_paths(self,foot,digit):
        from digit44 import Digit
        geom=Digit(digit,self.controls[foot][digit],origin=self.centers[foot])
        rows,_=tracks();return [dict(name=t['name'] if 'name' in t else str(i),material=t['mat'],points=geom.forward(t['p'])) for i,t in enumerate(rows)]
def audit():
    org=Organism();P=[];want=[]
    from digit44 import Digit
    import vascular45
    for j in range(7):
        for k in range(7):
            d=Digit(k,org.controls[j][k],origin=org.centers[j]);q=d.from_area(np.linspace(.1,.99,21),np.zeros(21),np.zeros(21));P.extend(q);want.extend([j+1]*len(q))
    P=np.array(P);out,owners=org.sample(*P.T);assert np.all(out>0) and np.array_equal(owners,want)
    route_checks=[]
    for j,foot in enumerate(org.feet):
        for kind,g in enumerate(foot.routes):
            q=np.concatenate([g['feed'],*g['ring'],*g['branches']])+np.r_[org.centers[j],0.]
            m=org.sample(*q.T)[0];good=np.isin(m,[org.map[16 if kind==0 else 18],org.b.I['blood']])
            route_checks.append(dict(foot=j,kind=kind,samples=len(q),bad=int(np.sum(~good))))
    # Confirm the existing 7 ink reservoirs in composed atlas.
    c=np.column_stack((org.centers,np.full(7,.105)));labels=org.sample(*c.T)[0]
    assert np.all(labels==org.b.I['ink']),labels
    # Compare new engine to direct primitive query for core region, without
    # foot & explicit port overlay.
    rng=np.random.default_rng(47);p=rng.uniform([-1,-.8,2.7],[1,.8,9.5],(3000,3))
    disagreement=int(np.count_nonzero(org.engine.sample(*p.T)!=org.b.sample(*p.T)));assert disagreement==0
    report=dict(body_primitives=len(org.b.P),named_organ_items=len(org.atlas.items),feet=7,digits=49,digit_centerline_samples=len(P),ink_reservoirs=len(labels),vascular_checks=route_checks,engine_reference_disagreements=disagreement,engine_reference_points=len(p),fiber_paths_per_digit=len(org.fiber_paths(0,0)),scope='static spread feet; clipped material query tests centerlines, not continuous or raw clearance')
    # Classify and retain inherited conduit flags; no silent deletion.
    Path('assembly47_report.json').write_text(json.dumps(report,indent=2));print(report)
if __name__=='__main__':audit()
