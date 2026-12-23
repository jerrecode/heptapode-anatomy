"""Repack the three independent limb conduits in a shared normal frame.
No cross-system priority hack: the actual tube endpoints are moved.
"""
import numpy as np,re,importlib
import hybrid as h
import network
b=h.b

from limb_frame44 import frame

LAYOUT={'artery':(.31,.53),'vein':(-.31,.53),'hydraulic':(0.,.61)}

def repack(layout=LAYOUT):
    old={p['name']:p for p in b.P}
    for j in range(7):
        p,et,n,r=frame(j)
        for k,(u,v) in layout.items():
            path=p+r[:,None]*(u*et+v*n)
            for i in range(24):
                for part in ('wall','lumen'):
                    q=old[f'radial{j}.limb{i}.{k}.{part}']
                    q['a'],q['b']=path[i].tolist(),path[i+1].tolist()
    h.f.e=importlib.reload(h.f.e)
    return h.f.e

def raw_check():
    """Global raw outer-wall clearances between the three conduit networks and
    selected nonvascular structures. Deliberate same-path junctions excluded."""
    allp=b.P; rows=[];names=['artery','vein','hydraulic']
    for j in range(7):
        tubes=[p for p in allp if re.fullmatch(fr'radial{j}\.limb\d+\.({"|".join(names)})\.wall',p['name'])]
        # Compare minimum segment-segment distance numerically? dense exterior
        # and centerline sampling, with conservative point-in-primitive tests.
        count=0;bad=0;conf={}
        for p in tubes:
            a=np.array(p['a']);z=np.array(p['b']);d=z-a;unit=d/np.linalg.norm(d)
            e=np.cross(unit,[0,0,1] if abs(unit[2])<.9 else [1,0,0]);e/=np.linalg.norm(e);f=np.cross(unit,e)
            th=np.arange(12)*np.pi/6;off=np.vstack(([0,0,0],p['r']*(np.cos(th)[:,None]*e+np.sin(th)[:,None]*f)))
            pts=(np.linspace(a,z,13)[:,None,:]+off).reshape(-1,3)
            count+=len(pts);hit=np.zeros(len(pts),bool);typ=p['name'].split('.')[-2]
            for q in allp:
                if q is p or q['name'].endswith('.lumen'):continue
                if re.fullmatch(fr'radial{j}\.limb\d+\.{typ}\.wall',q['name']):continue
                # Vessel passage through soft connective tissue/muscles is
                # a separate packing issue; report rigid/other conduit/nerve
                # intersections, not labeled muscle sharing.
                if q['mat'] not in [b.I[x] for x in ('bone','cartilage','nerve','arterial wall','venous wall','hydraulic wall','ink wall','airway wall','digestive wall')]:continue
                if q['kind']=='ell':lo=np.array(q['c'])-q['r'];hi=np.array(q['c'])+q['r']
                else:lo=np.minimum(q['a'],q['b'])-q['r'];hi=np.maximum(q['a'],q['b'])+q['r']
                if np.any(pts.max(axis=0)<lo) or np.any(pts.min(axis=0)>hi):continue
                ix=np.flatnonzero(np.all((pts>=lo)&(pts<=hi),axis=1));v=pts[ix]
                if not len(ix):continue
                m=np.sum(((v-q['c'])/q['r'])**2,axis=1)<=1 if q['kind']=='ell' else b.segment_distance(*v.T,q['a'],q['b'])<=q['r']
                if m.any():hit[ix[m]]=True;conf[q['name']]=conf.get(q['name'],0)+int(m.sum())
            bad+=int(hit.sum())
        rows.append(dict(limb=j,samples=count,bad_samples=bad,conflicts=conf))
    return rows

if __name__=='__main__':
    import json
    from pathlib import Path
    before=network.cross_audit(h.f.e,details=True);e=repack();after=network.cross_audit(e,details=True)
    raw=raw_check()
    result=dict(before=before,after=after,raw_wall=raw,layout=LAYOUT,maximum_join_gap_m=max(network.gaps()))
    Path(__file__).with_name('vascular44_report.json').write_text(json.dumps(result,indent=2))
    print('before',before['by_fluid']);print('after',after['by_fluid']);print('raw',[(r['limb'],r['bad_samples'],r['conflicts']) for r in raw])
