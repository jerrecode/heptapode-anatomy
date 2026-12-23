"""Small deterministic port route optimizer, no dense 3D allocation."""
import numpy as np
from itertools import product
def route_score(q,r,pr):
    q=np.asarray(q);parts=[]
    for a,b in zip(q,q[1:]):
        w=b-a;l=np.linalg.norm(w);w/=l
        u=np.cross(w,np.eye(3)[np.argmin(abs(w))]);u/=np.linalg.norm(u);v=np.cross(w,u)
        t=np.linspace(0,1,max(3,int(l/.009)+1));th=np.arange(12)*np.pi/6
        p=a+t[:,None]*(b-a)
        parts.append(np.concatenate([p,(p[:,None]+r*(np.cos(th)[None,:,None]*u+np.sin(th)[None,:,None]*v)).reshape(-1,3)]))
    p=np.concatenate(parts);lo=p.min(0);hi=p.max(0);bad=np.zeros(len(p),bool)
    for k,l,h,data in pr:
        if np.any(hi<l) or np.any(lo>h):continue
        if k=='ell':
            c,rr=data;bad|=(np.sum(((p-c)/rr)**2,axis=1)<1)
        else:
            a,b,rr=data;d=b-a;t=np.clip(((p-a)@d)/np.dot(d,d),0,1);bad|=np.linalg.norm(p-a-t[:,None]*d,axis=1)<rr
    return int(bad.sum()),float(np.linalg.norm(np.diff(q,axis=0),axis=1).sum())
def compiled(pr):
    out=[]
    for p in pr:
        if p['kind']=='ell':
            c,r=np.array(p['c']),np.array(p['r']);out.append(('ell',c-r,c+r,(c,r)))
        else:
            a,b,r=np.array(p['a']),np.array(p['b']),p['r'];out.append(('tube',np.minimum(a,b)-r,np.maximum(a,b)+r,(a,b,r)))
    return out
def optimize(atlas,pr,b):
    # Filter by vertical extent to reduce each candidate search.
    pr=compiled(pr);report=[]
    def change(n,points,port,path_reversed=False):
        for p in atlas.items:
            if p['name'].startswith(n+'.') and p['kind']=='path':p['q']=[list(x) for x in points]
        for g in atlas.geometry:
            if g['id']==n:
                l=float(np.linalg.norm(np.diff(points,axis=0),axis=1).sum());g['lumen_m3']*=l/g['length_m'];g.update(length_m=l,start=list(points[0]),end=list(points[-1]))
        for x in atlas.openings:
            if x['id']==port:x.update(point=list(points[0] if path_reversed else points[-1]),inside=list(points[1] if path_reversed else points[-2]))
    def select(n,port,start,prefix,theta,z,r,reverse=False):
        local=[p for p in pr if p[1][2]<z+.43 and p[2][2]>z-.43]
        def norm(frac,ang,zz):
            rx,ry=b.radii(zz);return np.array([frac*rx*np.cos(ang),frac*ry*np.sin(ang),zz])
        best=None
        for off,dz in product(np.linspace(-.48,.48,13),[-.12,0,.12]):
            outer=norm(1.025,theta+off,z+dz);inner=norm(.85,theta+off,z+dz)
            q=np.vstack((prefix,start,inner,outer)) if len(prefix) else np.vstack((start,inner,outer))
            score=route_score(q,r+.002,local)
            if best is None or score<best[0]:best=(score,q)
        score,q=best
        if score[0]:
            # Bend around the central vascular arc, not through its ossicles.
            for off,dz,m in product(np.linspace(-.48,.48,9),[-.18,.18],[-.2,0,.2]):
                w=norm(.59,theta+off+m,z+dz*.6);inner=norm(.85,theta+off,z+dz);outer=norm(1.025,theta+off,z+dz)
                q=np.vstack((prefix,start,w,inner,outer)) if len(prefix) else np.vstack((start,w,inner,outer))
                s=route_score(q,r+.002,local)
                if s<score:score,q=s,q
        change(n,q[::-1] if reverse else q,port,reverse)
        report.append(dict(name=n,buffered_samples_hit=score[0],length_m=score[1]))
    for j in range(7):
        a=j*2*np.pi/7
        for name,z,rev in [('inlet',6.43,True),('exhaust',7.86,False)]:
            n=f'resp.{j}.{name}';p=next(x for x in atlas.items if x['name']==n+'.wall');q=np.asarray(p['q']);start=q[-1] if rev else q[0]
            select(n,n+('_port' if name=='inlet' else ''),start,[],a,z,.025,rev)
            if name=='exhaust':
                # distinct exhaust path ID, outlet_port name.
                for x in atlas.openings:
                    if x['id']==f'resp.{j}.outlet_port':
                        w=next(p['q'] for p in atlas.items if p['name']==n+'.wall');x.update(point=w[-1],inside=w[-2])
    n='gut.rectum';p=next(x for x in atlas.items if x['name']==n+'.wall');q=np.array(p['q'])
    select(n,'gut.anus',q[1],q[:1],1.2,5.86,.036)
    n='voice.trachea';p=next(x for x in atlas.items if x['name']==n+'.wall');q=np.array(p['q'])
    select(n,'voice.outlet',q[3],q[:3],np.pi/2,8.80,.047)
    return report
