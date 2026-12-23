"""Local V45 candidate material field (flat reference hub and fixed leg tip).
Independent of whole-body legacy engine. Sample in bounded chunks.
"""
import numpy as np
from digit44 import Foot,NAMES,COLORS
from foot43 import Control,flat
import hub45 as h
from vascular45 import routes
def distance(p,q):
    u=q[1:]-q[:-1];off=p[:,None,:]-q[None,:-1,:]
    t=np.clip(np.sum(off*u,axis=-1)/np.maximum(np.sum(u*u,axis=-1),1e-30),0,1)
    return np.sqrt(np.min(np.sum((off-t[...,None]*u)**2,axis=-1),axis=1))
class FootAssembly:
    def __init__(self,controls=None,load=7000.,j=0):
        self.controls=[Control(0,1,.82)]*7 if controls is None else controls
        self.foot=Foot(self.controls,load=load);self.load=load
        self.routes=routes(j,self.controls)
        self.tubes=[]
        for kind,g in enumerate(self.routes):
            for name,lines,r in [('ring',g['ring'],g['ring_r']),('branch',g['branches'],g['branch_r']),('feed',[g['feed']],.005625)]:
                for k,q in enumerate(lines):
                    outer=r*1.25
                    self.tubes.append((kind,name,k,q,r,outer,q.min(axis=0)-outer,q.max(axis=0)+outer))
    def sample(self,p):
        p=np.asarray(p,float);sh=p.shape[:-1];p=p.reshape(-1,3)
        out=np.empty(len(p),np.uint8)
        for start in range(0,len(p),4096):
            a=p[start:start+4096];m=h.material(a,self.load)
            # V44 digitial reference field; hub precedence remains intentional.
            dm,owner,_=self.foot.material(a)
            m=np.where(m==0,dm,m)
            protected=np.isin(m,[8,9,10,11,12])
            arterial=np.zeros(len(a),np.uint8);venous=arterial.copy()
            for kind,name,k,q,r,outer,lo,hi in self.tubes:
                ids=np.flatnonzero(np.all((a>=lo)&(a<=hi),axis=1))
                if not len(ids):continue
                dist=distance(a[ids],q);t=arterial if kind==0 else venous
                t[ids]=np.maximum(t[ids],np.where(dist<=r,2,np.where(dist<=outer,1,0)))
            # Do not silently erase the opposite system or protected structure.
            cross=(arterial>0)&(venous>0)
            for t,wall,lumen in [(arterial,15,16),(venous,17,18)]:
                ok=(m>0)&~protected&~cross
                m=np.where(ok&(t==1),wall,m);m=np.where(ok&(t==2),lumen,m)
            out[start:start+len(a)]=m
        return out.reshape(sh)

def audit():
    import json
    from pathlib import Path
    results=[]
    for c in (0.,.5,1.):
        a=FootAssembly([Control(c,1,.82)]*7)
        n=bad=0;counts={}
        for kind,name,k,q,r,outer,lo,hi in a.tubes:
            m=a.sample(q);n+=len(q);b=int(np.count_nonzero(m!=(16 if kind==0 else 18)));bad+=b
            if b:counts[f'{kind}:{name}:{k}']=b
        results.append(dict(closure=c,centerline_samples=n,mismatches=bad,details=counts))
    Path('assembly45_report.json').write_text(json.dumps(results,indent=2));print(results)
    assert not any(x['mismatches'] for x in results)
if __name__=='__main__':audit()
