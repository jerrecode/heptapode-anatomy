"""Static cutaway models of local V45 candidate; no full-body mesh union."""
from pathlib import Path
import numpy as np, json,struct
from export43 import tube_mesh,ring_mesh,ellipsoid,glb
from digit44 import Digit,NAMES,COLORS
from vascular45 import routes,TA,SPEC
from foot43 import L,R
from foot43 import Control,flat,support,H
from hub45 import WIDTH
def tube(path,r,k=16):
    tan=np.gradient(path,axis=0);tan/=np.linalg.norm(tan,axis=1)[:,None]
    ref=np.eye(3)[np.argmin(abs(tan),axis=1)]
    n=np.cross(tan,ref);n/=np.linalg.norm(n,axis=1)[:,None];b=np.cross(tan,n)
    a=np.arange(k)*TA/k
    return tube_mesh(path[:,None,:]+r*(np.cos(a)[None,:,None]*n[:,None,:]+np.sin(a)[None,:,None]*b[:,None,:]))
def sector(j,lo,hi,z0,z1):
    # Radial-width-defined wedge. Construct boundary by arcs and radial sides;
    # cap with structured grid (not fan triangulation across concave arcs).
    rs=np.linspace(lo,hi,13);vs=np.linspace(0,1,25)
    r,v=np.meshgrid(rs,vs,indexing='ij')
    a0=j*TA/7+np.arcsin(np.minimum(WIDTH/r,1));a1=(j+1)*TA/7-np.arcsin(np.minimum(WIDTH/r,1))
    a=a0+(a1-a0)*v;xy=np.stack((r*np.cos(a),r*np.sin(a)),axis=-1)
    n,m=r.shape;verts=np.concatenate([np.column_stack((xy.reshape(-1,2),np.full(n*m,z))) for z in [z0,z1]])
    faces=[]
    for i in range(n-1):
        for k in range(m-1):
            p=i*m+k;q=p+1;s=p+m;t=s+1
            faces += [(p,q,s),(q,t,s),(p+n*m,s+n*m,q+n*m),(q+n*m,s+n*m,t+n*m)]
    edge=list(range(m))+[i*m+m-1 for i in range(1,n)]+list(range(n*m-2,(n-1)*m-1,-1))+[i*m for i in range(n-2,0,-1)]
    for p,q in zip(edge,edge[1:]+edge[:1]):faces += [(p,p+n*m,q),(q,p+n*m,q+n*m)]
    return verts,np.asarray(faces,np.uint32)
def main():
    directory=Path('models45');directory.mkdir(exist_ok=True);summary=[]
    for name,c in [('spread',0.),('half_closed',.5),('sealed',1.)]:
        controls=[Control(c,1,.82)]*7;parts=[]
        def part(n,geom,mat):parts.append((n,*geom,mat))
        for j,ctrl in enumerate(controls):
            d=Digit(j,ctrl)
            # Omit skin surfaces in cutaway? include named semi-independent
            # nodes, so visualizers may hide each digit envelope.
            part(f'Digit {j+1} surface',tube_mesh(d.surface(24,40)),6)
        ht=H-support(7000.)['compression_m']
        part('Annular cushion',ring_mesh(.14,.30,0,ht*.36,flat),5)
        part('Cartilage lower',ring_mesh(.14,.30,ht*.36,ht*.75,flat),8)
        part('Cartilage upper inner',ring_mesh(.14,.275,ht*.75,ht,flat),8)
        for j in range(7):
            part(f'Cartilage transition sector {j+1}',sector(j,.275,.30,ht*.75,ht),8)
            part(f'Load collar sector {j+1}',sector(j,.14,.30,ht,.16),9)
            # Inner radius at .075 leaves positive angular wedge? arcsin(.038/.075) > pi/7.
            # No retained bone below width/sin(pi/7).
            part(f'Dorsal plate sector {j+1}',sector(j,max(.075,WIDTH/np.sin(np.pi/7)+.0001),.30,.16,.19),9)
        part('Reservoir wall',ellipsoid((0,0,.105),(.058,.058,.032),flat),10)
        part('Ink volume',ellipsoid((0,0,.105),(.050,.050,.024),flat),11)
        part('Recessed ink outlet',ring_mesh(.008,.014,.025,.105,flat),10)
        part('Closed outlet valve',ring_mesh(.0001,.012,.025,.030,flat),12)
        for kind,g in enumerate(routes(0,controls)):
            mat=16 if kind==0 else 18;lab='arterial' if kind==0 else 'venous'
            for typ,qs,r in [('ring',g['ring'],g['ring_r']),('branch',g['branches'],g['branch_r']),('feed',[g['feed']],.005625)]:
                for j,q in enumerate(qs):part(f'{lab} {typ} {j+1}',tube(q,r),mat)
            # Directly map every axial lumen surface from its reference
            # coordinates; it is not an undeformed round pipe.
            tt,theta=np.meshgrid(np.linspace(0,1,65),np.arange(24)*TA/24,indexing='ij')
            xy,frac,*_=SPEC[kind];rad=R*(1-.65*tt)
            ref=np.stack((L*tt,rad*(xy[0]+frac*np.cos(theta)),rad*(xy[1]+frac*np.sin(theta))),axis=-1)
            for j,ctrl in enumerate(controls):part(f'{lab} axial {j+1}',tube_mesh(Digit(j,ctrl).forward(ref)),mat)
        out=directory/(name+'_vascular_cutaway.glb');glb(out,parts,COLORS,NAMES,'Heptapod V45')
        raw=out.read_bytes();magic,version,size=struct.unpack_from('<4sII',raw);assert magic==b'glTF' and version==2 and size==len(raw)
        summary.append(dict(file=str(out),bytes=size,mesh_nodes=len(parts),triangles=sum(len(q[2]) for q in parts)))
    Path('export45_report.json').write_text(json.dumps(summary,indent=2));print(summary)
if __name__=='__main__':main()
