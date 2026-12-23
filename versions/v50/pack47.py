"""Sample raw occupancy before exclusive material priority; separate interfaces."""
import numpy as np,json
import organs47 as o
def samples(p):
    if p['kind']=='ell':
        a=np.arange(20)*2*np.pi/20;t=np.linspace(.15,np.pi-.15,12);T,A=np.meshgrid(t,a,indexing='ij')
        v=np.stack((np.sin(T)*np.cos(A),np.sin(T)*np.sin(A),np.cos(T)),axis=-1).reshape(-1,3)
        return np.vstack((np.array(p['c'])+v*np.array(p['r']),p['c']))
    q=np.array(p['q']); pieces=[]
    for x,y in zip(q,q[1:]):
        w=y-x;length=np.linalg.norm(w);w/=length;u=np.cross(w,np.eye(3)[np.argmin(abs(w))]);u/=np.linalg.norm(u);v=np.cross(w,u)
        t=np.linspace(0,1,max(2,int(length/.012)+1));th=np.arange(12)*2*np.pi/12
        c=x+t[:,None]*(y-x)
        pieces.append(np.concatenate([c,(c[:,None]+p['r']*(np.cos(th)[None,:,None]*u+np.sin(th)[None,:,None]*v)).reshape(-1,3)]))
    return np.concatenate(pieces)
def audit():
    a=o.configure();b=o.b;pr=b.before47;engine=o.old.engine
    # compare all new exterior organ boundary and centerline samples to retained raw volumes
    rows=[]
    for item in a.items:
        if item['name'].endswith(('.lumen','.lining')):continue
        samples_=samples(item);p=samples_;lo=p.min(0);hi=p.max(0);bad=np.zeros(len(p),bool);names={}
        for q in pr:
            if q['kind']=='ell':
                c=np.array(q['c']);r=np.array(q['r']);l=c-r;h=c+r
            else:
                x=np.array(q['a']);y=np.array(q['b']);r=q['r'];l=np.minimum(x,y)-r;h=np.maximum(x,y)+r
            if np.any(hi<l) or np.any(lo>h):continue
            if q['kind']=='ell':inside=np.sum(((p-c)/r)**2,axis=1)<1-1e-8
            else:inside=b.segment_distance(*p.T,x,y)<=r
            if inside.any():names[q['name']]=int(inside.sum());bad|=inside
        # exterior is intended at explicit ports only. Track separately.
        exterior=b.envelope(*p.T)<0
        rows.append(dict(name=item['name'],system=item['system'],samples=len(p),retained_conflicts=int(bad.sum()),outside=int(exterior.sum()),retained_names=names))
    result=dict(rows=rows,summary={s:{'items':sum(x['system']==s for x in rows),'samples':sum(x['samples'] for x in rows if x['system']==s),'retained_conflicts':sum(x['retained_conflicts'] for x in rows if x['system']==s),'outside':sum(x['outside'] for x in rows if x['system']==s)} for s in ['digestive','respiratory','vocal']})
    return result
if __name__=='__main__':
    r=audit();open('packing47_report.json','w').write(json.dumps(r,indent=2));print(r['summary'])
    for row in r['rows']:
        if row['retained_conflicts'] or row['outside']:print(row['name'],row['retained_conflicts'],row['outside'],list(row['retained_names'])[:5])
