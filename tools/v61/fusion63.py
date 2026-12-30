"""Rebuild pelvic vessels as nested implicit surfaces. Build only dependency VTK."""
from pathlib import Path
import numpy as np
from vtkmodules.vtkCommonDataModel import vtkImageData
from vtkmodules.vtkFiltersCore import vtkFlyingEdges3D, vtkClipPolyData
from vtkmodules.util.numpy_support import numpy_to_vtk,vtk_to_numpy
from scipy.spatial import cKDTree
import junction63 as j
from junction63 import src

names=['Vein · Gonad, right','Radial vein root · Radial 3','Pelvic venous ring']
paths=[j.vessel(n,s) for n,s in zip(names,[9,9,14])]
origin=1000*src.a[-1]
m=src.h['groups']['body']
lo=np.array(m['lo'])*1000
scale=(np.array(m['hi'])*1000-lo)/65535

def surface(fraction,dx=4):
    allp=np.vstack(paths)
    start=allp[:,:3].min(0)-70
    size=np.ceil((allp[:,:3].max(0)+70-start)/dx).astype(int)
    field=np.full(tuple(size),100,dtype='f',order='F')
    for path in paths:
        for a,b in zip(path,path[1:]):
            d=b[:3]-a[:3]
            r=max(a[3],b[3])+dx*2
            left=np.floor((np.minimum(a,b)[:3]-r-start)/dx).astype(int)
            right=np.ceil((np.maximum(a,b)[:3]+r-start)/dx).astype(int)
            box=tuple(map(slice,left,right))
            x=np.ix_(*(np.arange(l,h,dtype='f')*dx+float(s) for l,h,s in zip(left,right,start)))
            t=np.clip(sum((u-float(a[i]))*float(d[i]) for i,u in enumerate(x))/float(d@d),0,1)
            dist=np.sqrt(sum((u-float(a[i])-t*float(d[i]))**2 for i,u in enumerate(x)))
            ra,rb=[v[3]+fraction*(v[4]-v[3]) for v in (a,b)]
            np.minimum(field[box],dist-(float(ra)+t*float(rb-ra)),out=field[box])
    im=vtkImageData()
    im.SetDimensions(*size)
    im.SetOrigin(*start)
    im.SetSpacing(dx,dx,dx)
    im.GetPointData().SetScalars(numpy_to_vtk(field.ravel(order='F')))
    iso=vtkFlyingEdges3D()
    iso.SetInputData(im)
    iso.ComputeNormalsOff()
    iso.SetValue(0,0.)
    iso.Update()
    poly=iso.GetOutput()
    verts=vtk_to_numpy(poly.GetPoints().GetData())
    # Remove only the two inlet caps, leaving the remainder of the ring intact.
    cut=np.full(len(verts),100.)
    for path in paths[:2]:
        a,b=path[:2,:3]
        delta=verts-a
        near=np.linalg.norm(delta,axis=1)<32
        cut[near]=delta[near]@((b-a)/np.linalg.norm(b-a))
    poly.GetPointData().SetScalars(numpy_to_vtk(cut))
    clip=vtkClipPolyData()
    clip.SetInputData(poly)
    clip.SetValue(0.)
    clip.Update()
    out=clip.GetOutput()
    xyz=vtk_to_numpy(out.GetPoints().GetData()).astype(float)
    faces=vtk_to_numpy(out.GetPolys().GetConnectivityArray()).reshape(-1,3)
    q=np.rint((xyz+origin-lo)/scale)
    assert q.min()>=0 and q.max()<=65535
    q,inv=np.unique(q.astype('<u2'),axis=0,return_inverse=True)
    f=inv.reshape(-1)[faces]
    f=f[(np.diff(np.sort(f,axis=1),axis=1)!=0).all(1)]
    # Collapse the shortest edge of each collinear quantized triangle.
    for _ in range(10):
        a,b,c=q.astype(np.int64)[f].transpose(1,0,2)
        bad=f[~np.any(np.cross(b-a,c-a),axis=1)]
        if not len(bad):
            return q,f
        for tri in bad:
            pts=q[tri]*scale
            i=np.argmin(np.linalg.norm(pts-np.roll(pts,-1,axis=0),axis=1))
            f[f==tri[i]]=tri[(i+1)%3]
        f=f[(np.diff(np.sort(f,axis=1),axis=1)!=0).all(1)]
    raise ValueError('degenerate mesh')

def inspect(q,f):
    edges=np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]])
    e,n=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    rim=e[n==1]
    print(len(q),len(f),'nonmanifold',sum(n>2),'Euler',len(np.unique(f))-len(e)+len(f),'rim',len(rim))
    return rim

def loops(q,f):
    edges=np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]])
    _,idx,n=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True,return_index=True)
    assert n.max()==2
    border=edges[idx[n==1]]
    links=dict(border)
    assert len(links)==len(border)
    rings=[]
    while links:
        chain=[next(iter(links))]
        while True:
            k=links.pop(chain[-1])
            if k==chain[0]: break
            chain.append(k)
        rings.append(np.array(chain))
    assert len(rings)==2
    return sorted(rings,key=lambda r:q[r,2].mean())

def join(q,r,s):
    # Traverse each loop in the direction opposite its boundary on the new face.
    r=r[::-1]
    xyz=q*scale
    s=np.roll(s,-np.linalg.norm(xyz[s]-xyz[r[0]],axis=1).argmin())
    def lengths(p):
        a=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xyz[np.r_[p,p[0]]],axis=0),axis=1))]
        return np.r_[a/a[-1],np.inf]
    u,v=lengths(r),lengths(s)
    i=k=0
    while i<len(r) or k<len(s):
        a,b=r[i%len(r)],s[k%len(s)]
        if u[i+1]<v[k+1]:
            i+=1
            yield a,r[i%len(r)],b
        else:
            k+=1
            yield a,s[k%len(s)],b

def build():
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    # Positive field outside. Reverse VTK's default orientation on external skin.
    layers=[]
    for depth in (0.,.5,1.):
        q,f=surface(depth)
        f=f[:,::-1] if depth==0 else f
        layers.append((q,f,loops(q,f)))
    q=np.vstack([a for a,_,_ in layers])
    shifts=np.cumsum([0]+[len(a) for a,_,_ in layers])
    faces=[f+shift for (_,f,_),shift in zip(layers,shifts)]
    rims=np.array([tri for a,b in zip(layers[0][2],layers[2][2])
                   for tri in join(q,a,b+shifts[2])])
    wall=np.vstack([faces[0],faces[2],rims])
    edges=np.vstack([wall[:,[0,1]],wall[:,[1,2]],wall[:,[2,0]]])
    codes=edges[:,0]*len(q)+edges[:,1]
    assert np.unique(codes).size==len(edges)
    assert np.array_equal(np.sort(codes),np.sort(edges[:,1]*len(q)+edges[:,0]))
    verts,ind=np.unique(wall,return_inverse=True)
    ind=ind.reshape(-1,3)
    graph=coo_matrix((np.ones(ind.size),(ind.ravel(),np.roll(ind,-1,axis=1).ravel())),shape=(len(verts),)*2)
    assert connected_components(graph,directed=False,return_labels=False)==1
    assert len(verts)-len(edges)//2+len(wall)==-4
    a,b,c=(q*scale)[wall].transpose(1,0,2)
    area=np.linalg.norm(np.cross(b-a,c-a),axis=1)
    assert area.min()>1e-8
    print('closed wall faces',len(wall),'minimum area mm2',area.min()/2)
    faces[0]=np.vstack([faces[0],rims])
    ids=np.array([[src.index[n+' · '+suffix] for n in names] for suffix in
                  ['outer coat','muscle coat','inner lining']])
    xyz=q*scale+lo-origin
    # Attribute triangles by nearest tube surface, splitting only rendering IDs.
    dist=[]
    for path in paths:
        pts=np.vstack([np.linspace(a,b,24) for a,b in zip(path,path[1:])])
        d,i=cKDTree(pts[:,:3]).query(xyz)
        dist.append(d-pts[i,3])
    dist=np.array(dist).T
    from blood63 import fluid
    v,t=fluid(layers[2][0],layers[2][1])
    for f,row in zip(faces,ids):
        owner=dist[f].mean(1).argmin(1)
        for k,part in enumerate(row):
            unique,inv=np.unique(f[owner==k],return_inverse=True)
            yield part,q[unique],inv.reshape(-1,3)

    # Assign terminal caps to the branch carrying each port.
    owner=dist[faces[2]].mean(1).argmin(1)
    owner=np.r_[owner,np.repeat([0,1],[len(r) for r in layers[2][2]])]
    for k,name in enumerate(names):
        unique,inv=np.unique(t[owner==k],return_inverse=True)
        yield src.index[name+' contents'],v[unique],inv.reshape(-1,3)

if __name__=='__main__':
    for part,q,f in build():
        print(part,len(q),len(f))
