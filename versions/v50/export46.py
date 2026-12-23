"""Representative mapped fascicle/nerve cutaways, grouped for low-memory viewing."""
from pathlib import Path
import numpy as np,json
from fibers46 import tracks
from digit44 import Digit,NAMES,COLORS
from foot43 import Control
from export45 import tube
from export43 import tube_mesh,glb
def main():
    directory=Path('models46');directory.mkdir(exist_ok=True)
    records=[];g,_=tracks()
    # Full spread/sealed foot cutaways incl. every terminal track; group
    # meshes by material and digit to avoid thousands of scene draw calls.
    for name,c in [('spread',0.),('sealed',1.)]:
        parts=[]
        for j in range(7):
            d=Digit(j,Control(c,1,.82));v,t=tube_mesh(d.surface(22,32))
            parts.append((f'digit {j+1} skin envelope',v,t,6))
            groups={}
            for tr in g:
                p=d.forward(tr['p']);r=min(tr['r'],.0013)
                # Constant-radius display lines only; centerline is exact.
                verts,faces=tube(p,r,k=6);groups.setdefault(tr['mat'],[]).append((verts,faces))
            for mat,ls in groups.items():
                vertices=[];tri=[];off=0
                for v,f in ls:vertices.append(v);tri.append(f+off);off+=len(v)
                parts.append((f'digit {j+1} {NAMES[mat]}',np.concatenate(vertices),np.concatenate(tri),mat))
        out=directory/(name+'_neuromuscular.glb');glb(out,parts,COLORS,NAMES,'Heptapod V46')
        raw=out.read_bytes();assert raw[:4]==b'glTF' and int.from_bytes(raw[8:12],'little')==len(raw)
        records.append(dict(path=str(out),bytes=len(raw),nodes=len(parts),triangles=sum(len(p[2]) for p in parts),scope='Grouped representative centerline display tubes; not complete volumetric muscle tissue or FEM mesh'))
    Path('export46_report.json').write_text(json.dumps(records,indent=2));print(records)
if __name__=='__main__':main()
