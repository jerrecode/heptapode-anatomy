"""Parameterized fiber and neural tracks within existing V44 material field.
These are representative fascicle centerlines, not individual muscle fibers.
"""
import numpy as np, json
from pathlib import Path
from digit44 import Digit,reference_material,NAMES,COLORS
from foot43 import Control,L,R
TA=2*np.pi
def ref(t,r,a):
    t,r,a=np.broadcast_arrays(t,r,a);scale=R*(1-.65*t)
    return np.stack((L*t,scale*r*np.cos(a),scale*r*np.sin(a)),-1)
def tracks():
    T=np.linspace(.01,.99,65);out=[]
    def add(name,p,mat,rad):
        assert np.all(reference_material(p)==mat),(name,np.unique(reference_material(p)))
        out.append(dict(name=name,p=p,mat=mat,r=rad))
    for k in range(8):
        a=k*TA/8;add(f'longitudinal bundle {k+1}',ref(T,.56,a),2,.0038)
        add(f'oblique helical band {k+1}',ref(T,.775,a-14*np.pi*T/8),20,.0028)
        add(f'elastin reinforcement {k+1}',ref(T,.775,a+np.pi/16-14*np.pi*T/8),27,.0023)
    # Opposite-hand fascicles split at elastin intersections; retain only
    # contiguous centerline intervals with material 20.
    for k in range(8):
        p=ref(np.linspace(.01,.99,257),.79,k*TA/8+14*np.pi*np.linspace(.01,.99,257)/8)
        good=reference_material(p)==20
        boundaries=np.flatnonzero(np.diff(np.r_[False,good,False]))
        for i,(a,b) in enumerate(zip(boundaries[::2],boundaries[1::2])):
            if b-a>=3:add(f'opposed oblique {k+1}.{i+1}',p[a:b],20,.0015)
    # Choose radial paths with all sample positions in transverse layer.
    angles=np.arange(128)*TA/128;rad=np.linspace(.205,.395,17)
    chosen=[]
    for sector in range(8):
        candidates=angles[(angles>=sector*TA/8)&(angles<(sector+1)*TA/8)]
        score=[]
        for a in candidates:
            checked=ref(np.full(17,.5),rad,a)
            score.append(np.all(reference_material(checked)==19))
        if not any(score):continue
        chosen.append(candidates[np.flatnonzero(score)[len(np.flatnonzero(score))//2]])
    for i,t in enumerate((np.arange(8)+.5)/8):
        for k,a in enumerate(chosen):add(f'transverse tier {i+1}.{k+1}',ref(np.full(17,t),rad,a),19,.0025)
    for k in range(4):
        add(f'tendon-like axial tract {k+1}',ref(T,.16,k*TA/4),7,.0025)
        add(f'peripheral nerve {k+1}',ref(T,.50,k*TA/4),21,.0018)
    add('central axial nerve cord',ref(T,0.,0.),13,.0040)
    # Six patches per exchange region at closest available sensory ganglion station.
    t=np.round(((np.arange(8)+.5)/8)*12)/12
    receptor=[]
    for i,s in enumerate(t):
        for k in range(6):
            a=(k*TA-np.pi/6)/6;p=ref(s,.915,a)
            if int(reference_material(p))==26:receptor.append(dict(region=i,point=p.tolist(),material=26))
    return out,receptor

def neural_graph():
    nodes=[{'id':'central','kind':'command'}];edges=[]
    for j in range(7):
        gang=f'foot{j}';nodes.append({'id':gang,'kind':'foot_ganglion'});edges.extend([['central',gang],[gang,'central']])
        for k in range(7):
            digit=f'{gang}.digit{k}';nodes.append({'id':digit,'kind':'digital_ganglion'});edges.extend([[gang,digit],[digit,gang]])
            for n in range(6):
                u=f'{digit}.motor{n}';nodes.append({'id':u,'kind':'motor_channel'});edges.append([digit,u])
            for n in range(8):
                u=f'{digit}.tactile{n}';nodes.append({'id':u,'kind':'tactile_region'});edges.append([u,digit])
            for n in range(3):
                u=f'{digit}.proprio{n}';nodes.append({'id':u,'kind':'proprioceptive_channel'});edges.append([u,digit])
    return nodes,edges

def main():
    from collections import Counter
    g,rec=tracks();nodes,edges=neural_graph()
    labels=Counter(NAMES[x['mat']] for x in g)
    data=dict(tracks=[{**x,'p':x['p'].tolist()} for x in g],receptors=rec,nodes=nodes,edges=edges)
    Path('neural46.json').write_text(json.dumps(data,separators=(',',':')))
    total=bad=0;worst=0.
    for c,st,fl in [(0,1,.82),(.25,.7,1.3),(.5,1.4,.75),(.75,1,1.2),(1,1,1)]:
        d=Digit(0,Control(c,st,fl))
        for tr in g:
            q=d.forward(tr['p']);r=d.inverse(q);m=d.material(q)
            worst=max(worst,float(np.max(abs(r-tr['p']))));total+=len(q);bad+=int(np.sum(m!=tr['mat']))
    assert bad==0,(bad,total)
    ids=[n['id'] for n in nodes];assert len(ids)==len(set(ids)) and all(a in ids and b in ids for a,b in edges)
    degree={n:[] for n in ids}
    for a,b in edges:degree[a].append(b)
    def reachable(src,dst):
        stack=[src];seen=set()
        while stack:
            n=stack.pop()
            if n==dst:return True
            if n in seen:continue
            seen.add(n);stack+=degree[n]
        return False
    for n in nodes:
        if n['kind']=='motor_channel':assert reachable('central',n['id'])
        if n['kind'] in ('tactile_region','proprioceptive_channel'):assert reachable(n['id'],'central')
    report=dict(representative_tracks_per_digit=len(g),track_types=dict(labels),sensory_markers_per_digit=len(rec),
        point_material_checks=total,label_mismatches=bad,max_roundtrip_error_m=worst,
        logical_nodes=len(nodes),logical_edges=len(edges),node_types=dict(Counter(n['kind'] for n in nodes)),
        scope='Representative centerlines only; widths and between-sample clearance not certified. Logical graph is not physical neurite routing through hub.')
    Path('fibers46_report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':main()
