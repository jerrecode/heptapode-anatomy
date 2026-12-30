"""Generate shader parameters from fitted sinus axes and test the moving meshes."""
import verify_fusion63 as atlas
import numpy as np
from pathlib import Path
import json
from venous64 import run

def check():
    q,ids,m=atlas.q,atlas.ids,atlas.m
    step=(np.array(m['hi'])-m['lo'])/65535
    xyz=q*step+m['lo']
    source=[]
    # Restrict collision checks to a conservative box around each assembly.
    for index,k in enumerate([3165,3197,3201]):
        sinus=xyz[ids==k+3].reshape(2,9,14,3)[0].mean(1)
        axis=(sinus[-1]-sinus[0])/2.4
        center=sinus[0]+1.1*axis
        radius=np.linalg.norm(axis)
        axis/=radius
        start=np.flatnonzero(ids==k)[0]
        ix=np.arange(start,start+140)
        assert np.array_equal(ids[ix],np.repeat([k,k+1],70))
        data=xyz[ix]-center
        perp=data-(data@axis)[:,None]*axis
        v=(np.arange(140)%35//7)/4
        u=(np.arange(140)%7-3)/3
        gain=(1-u*u)**.8*v*np.sin(np.pi/2*np.minimum(1,v+.25))
        disp=perp/np.linalg.norm(perp,axis=1)[:,None]*(gain*radius)[:,None]
        assert np.max(abs(disp[v==0]))==0
        near=np.linalg.norm(xyz[atlas.lining]-center,axis=2).min(1)<4*radius
        inner=atlas.surface(atlas.lining[near])
        faces=[atlas.f[ids[atlas.f[:,0]]==p] for p in (k,k+1)]
        ff=np.vstack(faces)-start
        def normals(x):
            a,b,c=x[ff].transpose(1,0,2)
            return np.cross(b-a,c-a)
        orig=normals(data)
        base=q[ix].copy()
        ratio=1
        for opening in np.linspace(.09,.67,31):
            delta=disp*(opening-.30)
            q[ix]=base+delta/step
            normal=normals(data+delta)
            ratio=min(ratio,np.min((normal*orig).sum(1)/(orig*orig).sum(1)))
            leaf=[atlas.surface(f) for f in faces]
            hits=[atlas.contacts(inner,l) for l in leaf]+[atlas.contacts(*leaf)]
            if any(hits): raise ValueError((k,opening,hits))
        q[ix]=base
        print('valve',k,'min projected area ratio',ratio)
        assert ratio>0
        def vec(a): return 'vec3('+','.join(map(str,a.tolist()))+')'
        source.append(f'if(id=={k}u||id=={k+1}u) q=flex64(q,gl_VertexID-{start},{vec(center)},{vec(axis)},{radius},opening64[{index}]);')
    return ''.join(source)

if __name__=='__main__':
    atlas.q=atlas.q.astype(float)
    code=check()
    Path('outputs/v63/flex64.txt').write_text(code)
