"""Static cutaway meshes, grouped by tissue to limit scene overhead."""
from collections import defaultdict
from pathlib import Path
import numpy as np,json,struct
import anatomy44 as a
import foot43 as f
from export43 import tube_mesh,glb,foot_parts
def main():
    org=a.Organism();groups=defaultdict(list)
    theta=np.linspace(0,2*np.pi,12,endpoint=False);t=np.linspace(.001,np.pi-.001,10)
    T,A=np.meshgrid(t,theta,indexing='ij')
    sphere=np.stack((np.sin(T)*np.cos(A),np.sin(T)*np.sin(A),np.cos(T)),axis=-1)
    for p in a.engine.P:
        if p['kind']=='ell':
            rings=sphere*np.asarray(p['r'])+np.asarray(p['c'])
        else:
            x,y=np.asarray(p['a']),np.asarray(p['b']);v=y-x;length=np.linalg.norm(v)
            if length<1e-10:continue
            u=v/length;ref=np.eye(3)[np.argmin(abs(u))];n=np.cross(u,ref);n/=np.linalg.norm(n);w=np.cross(u,n)
            circ=p['r']*(np.cos(theta)[:,None]*n+np.sin(theta)[:,None]*w)
            rings=np.stack((x+circ,y+circ))
        groups[p['mat']].append(tube_mesh(rings))
    for j,foot in enumerate(org.feet):
        shift=np.r_[foot.origin,0.]
        # foot_parts assumes origin=0 for hub components; digit coordinates
        # are already world coordinates. Omit obsolete vertical ink inlet.
        local=f.Foot([x.u for x in foot.digits],load=foot.load)
        for name,v,t,mat in foot_parts(local):
            if name=='inlet duct wall':continue
            groups[int(a.MAP[mat])].append((v+shift,t))
    parts=[]
    for mat,h in groups.items():
        v=[];tr=[];off=0
        for vv,tt in h:v.append(vv);tr.append(tt+off);off+=len(vv)
        parts.append((a.b.M[mat]['name'],np.concatenate(v),np.concatenate(tr),mat))
    colors=np.array([[int(m['color'][i:i+2],16) for i in (1,3,5)] for m in a.b.M]);names=[m['name'] for m in a.b.M]
    out=Path('models44/composite_body.glb');glb(out,parts,colors,names,'Heptapod V44')
    raw=out.read_bytes();magic,version,length=struct.unpack_from('<4sII',raw);assert magic==b'glTF' and version==2 and length==len(raw)
    size=struct.unpack_from('<I',raw,12)[0];doc=json.loads(raw[20:20+size]);assert len(doc['meshes'])==len(parts)
    report=dict(mesh_groups=len(parts),vertices=sum(len(v) for _,v,_,_ in parts),triangles=sum(len(t) for _,_,t,_ in parts),bytes=len(raw),scope='static overlapping primitive surfaces; not boolean union, not FEM mesh')
    Path('export44_report.json').write_text(json.dumps(report,indent=2));print(report)
if __name__=='__main__':main()
