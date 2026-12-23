"""Organ topology, visible lumen & independently sampled raw interface audit."""
import numpy as np,json
from pathlib import Path
from collections import defaultdict,deque
from whole47 import Organism
import pack47
def test():
    o=Organism();a=o.atlas;b=o.b
    rows=[];cross=[];by_system=defaultdict(list)
    lumen_items=[p for p in a.items if p['name'].endswith('.lumen')]
    def centers(p):
        if p['kind']=='ell':return np.array([p['c']])
        return np.concatenate([np.linspace(x,y,max(3,int(np.linalg.norm(np.array(y)-x)/.008)+1)) for x,y in zip(p['q'],p['q'][1:])])
    for p in lumen_items:
        q=centers(p);inside=b.envelope(*q.T)>=0;m=o.sample(*q.T)[0]
        bad=inside&(m!=b.I[p['material']]);rows.append(dict(name=p['name'],material=p['material'],samples=int(inside.sum()),bad=int(bad.sum()),labels={b.M[int(k)]['name']:int(np.count_nonzero(m[bad]==k)) for k in np.unique(m[bad])}))
    # Air/blood and digestive/air raw outer-wall boundary intersections.
    # Check each new fluid path surface against incompatible fluid interiors;
    # expected same-fluid junctions and contact with surrounding wall omitted.
    qlist=[];meta=[]
    for p in lumen_items:
        q=pack47.samples(p);qlist.append(q);meta.append((p,q.min(0),q.max(0)))
    for i,(p,lo,hi) in enumerate(meta):
        q=qlist[i]
        for j,(s,l,h) in enumerate(meta):
            if i==j or s['material']==p['material'] or np.any(hi<l) or np.any(lo>h):continue
            bad=np.zeros(len(q),bool)
            if s['kind']=='ell':bad=np.sum(((q-np.array(s['c']))/np.array(s['r']))**2,axis=1)<1-1e-8
            else:
                for x,y in zip(s['q'],s['q'][1:]):bad|=b.segment_distance(*q.T,x,y)<s['r']
            if np.any(bad):cross.append(dict(a=p['name'],b=s['name'],sample_hits=int(bad.sum())))
    graph=defaultdict(list)
    for e in a.edges:graph[e['source']].append(e['target'])
    def reach(x,y):
        todo=deque([x]);seen=set()
        while todo:
            k=todo.popleft()
            if k==y:return True
            if k in seen:continue
            seen.add(k);todo.extend(graph[k])
        return False
    assert reach('gut.mouth','gut.anus')
    assert all(reach(f'resp.{j}.inlet_port',f'resp.{j}.outlet_port') and reach(f'resp.{j}.inlet_port','voice.outlet') and reach(f'radial{j}.vein9',f'radial{j}.artery9') for j in range(7))
    # Retained intersections categorized by intended target junction.
    pack=json.loads(Path('packing47_report.json').read_text());unexpected=[];intended=[]
    for r in pack['rows']:
        if not r['retained_conflicts']:continue
        n=r['name'];match=n.split('.');j=match[1]
        typ='vein' if 'pulmonary_supply' in n else 'artery' if 'pulmonary_return' in n else None
        if typ and all(k.startswith(f'radial{j}.{typ}') for k in r['retained_names']):intended.append(r)
        else:unexpected.append(r)
    result=dict(graph_edges=len(a.edges),digestive_graph_path=True,respiratory_graph_paths=7,vocal_graph_paths=7,pulmonary_graph_paths=7,centerline_samples=sum(x['samples'] for x in rows),centerline_mismatches=sum(x['bad'] for x in rows),affected_lumens=[x for x in rows if x['bad']],raw_incompatible_fluid_pairs=cross,retained_intended_join_samples=sum(x['retained_conflicts'] for x in intended),retained_unexpected_samples=sum(x['retained_conflicts'] for x in unexpected),retained_unexpected=unexpected,scope='sample-based raw fluid interfaces and visible centerline test; topology reachability is not patency proof')
    Path('verification47.json').write_text(json.dumps(result,indent=2));print({k:v for k,v in result.items() if k not in ['affected_lumens','raw_incompatible_fluid_pairs']});print('affected lumens',len(result['affected_lumens']),'raw pairs',len(cross))
    for k in result['affected_lumens'][:20]:print(k)
    for k in cross[:20]:print(k)
if __name__=='__main__':test()
