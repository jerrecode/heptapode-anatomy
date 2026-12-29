"""Local pelvic confluence in mm. Sample a union of interpolated-radius tubes."""
import json
from pathlib import Path
import numpy as np
from scipy import ndimage
import ports62 as src

def vessel(name, sides):
    radii=[]
    for layer,n,face in [('outer coat',sides,0),('inner lining',max(8,sides-2),1)]:
        rings=src.xyz[src.labels==src.index[name+' · '+layer]].reshape(2,-1,n,3)[face]
        center=rings.mean(axis=1)
        radii.append(np.linalg.norm(rings-center[:,None],axis=2).mean(axis=1))
    axis=src.centers(name,sides)
    if np.any(radii[0]<=radii[1]) or np.any(radii[1]<=0):
        raise ValueError(name)
    return 1000*np.column_stack((axis-src.a[-1],*radii))

def anatomy():
    a=vessel('Vein · Gonad, right',9)
    b=vessel('Radial vein root · Radial 3',9)
    c=vessel('Pelvic venous ring',14)
    ring=c[:-1]
    i=np.argmin(np.linalg.norm(ring[:,:3],axis=1))
    return a,b,ring[(i+np.arange(-6,7))%len(ring)]

def sample(paths,dx):
    if dx not in (1,2):
        raise ValueError('grid spacing must be 1 or 2 mm')
    grid=np.arange(-100,101,dx,dtype=np.float32)
    volume=np.zeros((len(grid),)*3,np.uint8)
    for path in paths:
        for a,b in zip(path,path[1:]):
            r=max(a[3],b[3])
            lo=np.searchsorted(grid,np.minimum(a,b)[:3]-r)
            hi=np.searchsorted(grid,np.maximum(a,b)[:3]+r,side='right')
            if np.any(lo>=hi):
                continue
            box=tuple(map(slice,lo,hi))
            coords=np.ix_(*(grid[s] for s in box))
            d=b[:3]-a[:3]
            t=np.clip(sum((x-a[i])*float(d[i]) for i,x in enumerate(coords))/float(d@d),0,1)
            dist=sum((x-float(a[i])-t*float(d[i]))**2 for i,x in enumerate(coords))
            local=volume[box]
            for label,k in [(1,3),(2,4)]:
                mask=dist<=(float(a[k])+t*float(b[k]-a[k]))**2
                local[mask]=np.maximum(local[mask],label)
    return volume

def connected(mask,ports):
    labels,_=ndimage.label(mask)
    values=labels[tuple(ports.T)]
    return bool(values[0] and np.all(values==values[0]))

def check(paths,dx):
    a,b,c=paths
    targets=np.array([a[-5,:3],b[-3,:3],c[5,:3],c[7,:3]])
    ports=np.rint((targets+100)/dx).astype(int)
    vol=sample(paths,dx)
    lumen=vol==2
    if not connected(lumen,ports):
        raise ValueError('blocked junction')
    # Require a central passage after removing 4 mm of boundary voxels.
    core=ndimage.binary_erosion(lumen,iterations=4//dx)
    if not connected(core,ports):
        raise ValueError('narrow junction')
    blocked=lumen.copy()
    blocked[:,:,int(160/dx)]=False
    if connected(blocked,ports):
        raise ValueError('occlusion control failed')
    adjacent=ndimage.binary_dilation(lumen)&(vol==0)
    return vol,dict(dx_mm=dx,volume_ml=float(lumen.sum()*dx**3/1000),
                    exposed_voxels=int(adjacent.sum()),ports=ports.tolist())

def build():
    paths=anatomy()
    results=[]
    for dx in [2,1]:
        vol,r=check(paths,dx)
        results.append(r)
    change=abs(results[0]['volume_ml']/results[1]['volume_ml']-1)
    if change>.02 or results[1]['exposed_voxels']:
        raise ValueError(results)
    out=Path('outputs/v63')
    out.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(out/'pelvis.npz',labels=vol,gonad=paths[0],radial=paths[1],ring=paths[2],
                        origin_m=src.a[-1]-.1,spacing_m=.001)
    report=dict(grids=results,relative_change=change)
    (out/'pelvis.json').write_text(json.dumps(report,indent=2))
    print(report)

if __name__=='__main__':
    build()
