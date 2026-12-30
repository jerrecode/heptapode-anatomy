"""Conforming blood domain, two terminal flux sections and valve-fit audit."""
import numpy as np
from fusion63 import src,paths,origin,scale,lo,names,loops

def fluid(q,f):
    # Reverse the actual inner lining and span each terminal loop with a fan.
    f=f[:,::-1]
    ends=loops(q,f)
    points=list(q[r].mean(0).round() for r in ends)
    caps=[]
    for i,r in enumerate(ends):
        caps.append(np.column_stack([np.roll(r,-1),r,np.full(len(r),len(q)+i)]))
    q=np.vstack([q,points]).astype('<u2')
    f=np.vstack([f,*caps])
    xyz=q*scale+lo-origin
    a,b,c=xyz[f].transpose(1,0,2)
    assert np.linalg.norm(np.cross(b-a,c-a),axis=1).min()>1e-8
    vol=np.einsum('ij,ij->',a,np.cross(b,c))/6e6
    assert vol>0
    print('Blood domain L',vol,'terminal faces',sum(map(len,caps)))
    return q,f

def margin(x,path):
    gap=np.full(len(x),-np.inf)
    for a,b in zip(path,path[1:]):
        d=b[:3]-a[:3]
        t=np.clip((x-a[:3])@d/(d@d),0,1)
        gap=np.maximum(gap,a[4]+t*(b[4]-a[4])-np.linalg.norm(x-a[:3]-t[:,None]*d,axis=1))
    return gap

def audit():
    for k,i in [(3165,0),(3197,1),(3201,1)]:
        assert src.p[k][0].startswith(names[i]+' valve')
        for lab,ix in [('leaflets',[k,k+1]),('hinge',[k+2]),('sinus',[k+3])]:
            x=src.xyz[np.isin(src.labels,ix)]*1000-origin
            g=margin(x,paths[i])
            print(k,lab,len(g),'branch margin mm',round(g.min(),3),round(g.max(),3),
                  'inside ring',int((margin(x,paths[2])>0).sum()))
if __name__=='__main__':
    audit()

def fit(pos,ids,h,parts):
    from scipy.spatial.transform import Rotation
    from vtkmodules.vtkCommonDataModel import vtkPolyData,vtkCellArray
    from vtkmodules.vtkCommonCore import vtkPoints
    from vtkmodules.vtkFiltersCore import vtkImplicitPolyDataDistance
    from vtkmodules.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
    xyz=[];tri=[];n=0
    for part,q,f in parts[-3:]:
        assert h['parts'][part][0].endswith(' contents')
        xyz.append(q);tri.append(f+n);n+=len(q)
    v,inv=np.unique(np.vstack(xyz),axis=0,return_inverse=True)
    t=inv.ravel()[np.vstack(tri)]
    mesh=vtkPolyData()
    pts=vtkPoints();pts.SetData(numpy_to_vtk(v*scale+lo-origin,deep=True))
    cells=vtkCellArray()
    cells.SetData(3,numpy_to_vtkIdTypeArray(t.ravel().astype(np.int64),deep=True))
    mesh.SetPoints(pts);mesh.SetPolys(cells)
    sdf=vtkImplicitPolyDataDistance();sdf.SetInput(mesh)
    for k,i,frac in [(3165,0,.42),(3197,1,.35),(3201,1,.70)]:
        path=paths[i]
        distances=np.r_[0,np.cumsum(np.linalg.norm(np.diff(path[:,:3],axis=0),axis=1))]
        arc=distances[-1]*frac
        idx=np.searchsorted(distances,arc)
        a,b=path[idx-1],path[idx]
        target=a+(b-a)*((arc-distances[idx-1])/(distances[idx]-distances[idx-1]))
        tangent=b[:3]-a[:3];tangent/=np.linalg.norm(tangent)
        sinus=(pos[ids==k+3]*scale+lo-origin).reshape(2,9,14,3)[0].mean(1)
        axis=(sinus[-1]-sinus[0])/2.4
        center=sinus[0]+1.1*axis
        rot=Rotation.align_vectors(tangent,axis/np.linalg.norm(axis))[0]
        allids=np.flatnonzero((ids>=k)&(ids<=k+3))
        rel=rot.apply(pos[allids]*scale+lo-origin-center)
        leaf=ids[allids]<k+2
        for fac in np.arange(1.,.89,-.01):
            q=np.rint((target[:3]+rel*fac+origin-lo)/scale)
            x=q*scale+lo-origin
            worst=max(sdf.EvaluateFunction(p) for p in x[leaf])
            if worst<-.025 and margin(x,paths[2]).max()<-1:
                break
        else:
            raise ValueError((k,worst,margin(x,paths[2]).max()))
        assert q.min()>=0 and q.max()<=65535
        pos[allids]=q
        print('valve',k,'fraction',frac,'scale',round(fac,2),'min leaflet clearance mm',-worst)
        for part in range(k,k+4):
            row=h['parts'][part]
            row[5:8]=((x[ids[allids]==part].mean(0)+origin)/1000).tolist()
            row[0]=row[0].split(' valve ')[0]+f' valve {frac:.2f} '+row[0].split(' valve ')[1].split(' ',1)[1]
        entry=h['valves'][h['parts'][k][9]]
        entry[0]=names[i]+f' valve {frac:.2f}'
        entry[2]=round(entry[2]*fac,2)
