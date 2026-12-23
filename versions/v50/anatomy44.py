"""Rest-pose composed anatomy: V43 terminal solid plus repaired old trunk.
A model instance is static at the limb roots; moving foot attachment ducts
must be re-routed before a whole-body dynamic simulation can use them.
"""
import numpy as np
import importlib,re,json
from pathlib import Path
import vascular44 as v
import digit44 as d
import foot43 as f
h=v.h;b=h.b
# Snapshot of legacy input, used once per interpreter for this composite.
READY=False
def configure():
    global READY,engine,MAP
    if READY:return
    v.repack()
    # Remove obsolete plantar primitives and fan capsule outlines.
    b.P[:]=[p for p in b.P if '.foot.' not in p['name'] and '.digit' not in p['name']]
    h.f.digits.clear()
    # Reroute the final ink segment into the new proximal chamber.
    # This rest-pose duct bends down beside the leg tip before turning inward.
    for j,path in enumerate(h.paths):
        a=j*2*np.pi/7;c=np.array(h.f.centers[j]);last=path[-2];target=c.copy();target[2]=.105
        elbow=last.copy();elbow[2]=.105
        last_name=f'radial{j}.ink supply{len(path)-2}'
        for p in b.P:
            if p['name'] in (last_name+'.wall',last_name+'.lumen'):p['b']=elbow.tolist()
        # Add second short segment (same tube system, union at the elbow).
        wall_name=f'radial{j}.new plantar feed'
        b.hollow(wall_name,'ink wall','ink',elbow,target,.009,.003)
    # Continuous legacy mantle and legs only; terminal feet now separate.
    def envelope(x,y,z):
        rx,ry=b.radii(z);rr=np.sqrt((x/rx)**2+(y/ry)**2)
        dep=np.where((z>=2.7)&(z<=10.06),(1-rr)*np.minimum(rx,ry),-1.)
        for j in range(7):
            a=j*2*np.pi/7
            def lp(t):return b.radial(a,.32+2.35*t,2.78*(1-t)**.85+.17*t)
            for k in range(24):
                t=k/24;dep=np.maximum(dep,.24-.12*t-b.segment_distance(x,y,z,lp(t),lp((k+1)/24)))
        return dep
    b.envelope=envelope
    # Append only new material types to legacy catalogue; retain IDs.
    mapping={0:'outside',1:'muscle',2:'muscle',3:'fascia',4:'dermis',5:'fat',6:'skin',7:'tendon',8:'cartilage',
              9:'bone',10:'ink wall',11:'ink',12:'valve leaflet',13:'nerve',14:'pigment epithelium'}
    for ix,name in enumerate(d.NAMES[15:],15):
        label='digit '+name
        color='#'+''.join(f'{c:02x}' for c in d.COLORS[ix])
        b.material(label,color,1050,5e4);b.I[label]=len(b.M)-1;mapping[ix]=label
    MAP=np.array([b.I[mapping[ix]] for ix in range(len(d.NAMES))],np.uint8)
    engine=importlib.reload(h.f.e);READY=True

class Organism:
    def __init__(self,controls=None,loads=None):
        configure()
        controls=[[f.Control() for k in range(7)] for j in range(7)] if controls is None else controls
        if len(controls)!=7 or any(len(row)!=7 for row in controls):raise ValueError('7x7 controls')
        loads=np.full(7,7000.) if loads is None else np.asarray(loads,float)
        if loads.shape!=(7,):raise ValueError('loads')
        self.feet=[d.Foot(row,origin=np.array(c)[:2],load=loads[j]) for j,(row,c) in enumerate(zip(controls,h.f.centers))]
        self.feeds=[[p for p in engine.P if p['name'] in (f'radial{j}.new plantar feed.wall',f'radial{j}.new plantar feed.lumen')] for j in range(7)]
        self.hard=np.array([b.I[n] for n in ('bone','marrow','cartilage','nerve','arterial wall','venous wall','blood','hydraulic wall','hydraulic fluid')])
    def sample(self,x,y,z):
        x,y,z=np.broadcast_arrays(x,y,z);shape=x.shape;pts=np.column_stack((x.ravel(),y.ravel(),z.ravel()))
        out=engine.sample(*pts.T).reshape(-1);owner=np.zeros(len(pts),np.uint8);hits=np.zeros(len(pts),np.uint8)
        # Body engine clips ink duct at the old limb envelope; explicit terminal
        # continuation now reinstated inside the new hub volume, not in space.
        for j,foot in enumerate(self.feet):
            c=np.asarray(foot.origin);delta=pts[:,:2]-c
            ids=np.flatnonzero((np.linalg.norm(delta,axis=1)<f.horizontal_bound(foot)+.02)&(pts[:,2]<.27)&(pts[:,2]>-1.2))
            if not len(ids):continue
            pp=pts[ids];m,digit,multi=foot.material(pp);mapped=MAP[m]
            rr=np.linalg.norm(pp[:,:2]-c,axis=1)
            # Old vertical inlet above the chamber is unnecessary and would
            # cut through the distal leg; replace it with supporting fascia.
            inlet=(rr<=.013)&(pp[:,2]>.137)&(pp[:,2]<=.21)
            mapped[inlet & np.isin(m,[10,11])]=b.I['fascia']
            # Keep genuine hard and vascular limb tissue in the attachment.
            take=(m>0)&(~np.isin(out[ids],self.hard))
            out[ids[take]]=mapped[take];owner[ids[digit>0]]=j+1;hits[ids]+=multi
            # Last elbow/tube intentionally passes within soft central hub.
            for p in self.feeds[j]:
                q=b.segment_distance(*pp.T,p['a'],p['b'])<=p['r']
                take=q & (m>0) & (~np.isin(out[ids],self.hard));out[ids[take]]=p['mat']
        return out.reshape(shape),owner.reshape(shape),hits.reshape(shape)

def audit():
    org=Organism();rng=np.random.default_rng(42);pts=[]
    for foot in org.feet:
        for digit in foot.digits:
            q=digit.from_area(np.linspace(.10,.99,31),np.zeros(31),np.zeros(31));pts.extend(q)
    pts=np.array(pts);out,owner,hits=org.sample(*pts.T);assert np.all(out>0) and np.all(owner>0) and np.all(hits==1)
    c=np.array(h.f.centers);p=c.copy();p[:,2]=.105
    labels=org.sample(*p.T)[0];assert np.all(labels==b.I['ink']),labels
    # Check new rest-pose duct inside hub only, along straight segment;
    # expected ink even where older envelope did not include that volume.
    check=[]
    for j in range(7):
        tube=next(x for x in b.P if x['name']==f'radial{j}.new plantar feed.lumen')
        q=np.linspace(tube['a'],tube['b'],51);lab=org.sample(*q.T)[0]
        check.append(dict(foot=j,samples=len(q),bad=int(np.count_nonzero(lab!=b.I['ink']))))
    assert not any(x['bad'] for x in check),check
    return dict(digits=49,digit_centerline_samples=len(pts),empty=0,ambiguous=0,local_reservoirs=len(labels),feed_checks=check,
                body_primitives=len(b.P),body_materials=len(b.M),scope='static spread feet; no dynamic duct deformation')

if __name__=='__main__':
    r=audit();Path(__file__).with_name('assembly44_report.json').write_text(json.dumps(r,indent=2));print(r)
