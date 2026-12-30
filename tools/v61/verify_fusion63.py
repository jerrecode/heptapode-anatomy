"""Decode the final atlas as WebGL does and weld rendering seams by position."""
import json,base64,zlib
from pathlib import Path
import numpy as np
s=Path('Genesis-V63-Flow.html').read_text()
h=json.JSONDecoder().raw_decode(s.split('const H=',1)[1])[0]
m=h['groups']['body']
raw=zlib.decompress(base64.b64decode(s.split('id="data" type="text/plain">')[1].split('<')[0]))
assert sum(h['sizes'])==len(raw)
a,b,c=np.cumsum(h['sizes'][:3])
v=np.frombuffer(raw[:a],'u1').reshape(2,3,-1).astype('i4')
q=np.cumsum(v[0]+v[1]*256,axis=1).T%65536
ids=np.frombuffer(raw[a:b],'<u2')
x=np.frombuffer(raw[b:c],'u1').reshape(4,-1).astype('i8')
u=x[0]+256*x[1]+65536*x[2]+16777216*x[3]
f=np.cumsum(np.where(u%2,-((u+1)//2),u//2)).reshape(-1,3)
assert len(q)==len(ids)==m['nv'] and f.size==m['ni'] and f.min()>=0 and f.max()<len(q)
offset=0
for r in m['ranges']:
    assert r[2]==offset
    offset+=r[3]
assert offset==m['ni']
which=np.isin(ids[f[:,0]],[2930,2938,2945,2981,3005,3026])
w=f[which]
assert w.min()>=921593
vertices,t=np.unique(q[w.ravel()],axis=0,return_inverse=True)
t=t.reshape(-1,3)
e=np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]])
key=e[:,0]*len(vertices)+e[:,1]
assert np.unique(key).size==len(e)
assert np.array_equal(np.sort(key),np.sort(e[:,1]*len(vertices)+e[:,0]))
p=vertices*((np.array(m['hi'])-m['lo'])/65535)+m['lo']
a,b,c=p[t].transpose(1,0,2)
volume=np.einsum('ij,ij->',a,np.cross(b,c))/6
print('faces',len(t),'signed volume L',volume*1000)
assert volume>0

# Compare surfaces by quantized positions across all three rendering IDs.
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
blood=f[np.isin(ids[f[:,0]],[2982,3006,3027])]
lining=f[np.isin(ids[f[:,0]],[2981,3005,3026])]
assert blood.min()>=921593
vertices,inv=np.unique(q[np.r_[blood,lining].ravel()],axis=0,return_inverse=True)
t,l=np.split(inv.reshape(-1,3),[len(blood)])
assert len(t)-len(l)==117
def keys(tri):
    return np.sort(tri@np.array([len(vertices)**2,len(vertices),1],dtype=np.int64))
assert len(np.setdiff1d(keys(l[:,::-1]),keys(t)))==0
edges=np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]])
key=edges[:,0]*len(vertices)+edges[:,1]
assert np.unique(key).size==len(key)
assert np.array_equal(np.sort(key),np.sort(edges[:,1]*len(vertices)+edges[:,0]))
graph=coo_matrix((np.ones(len(edges)),edges.T),shape=(len(vertices),)*2)
assert connected_components(graph,directed=False,return_labels=False)==1
assert len(vertices)-len(edges)//2+len(t)==0
p=vertices*((np.array(m['hi'])-m['lo'])/65535)+m['lo']
a,b,c=p[t].transpose(1,0,2)
litres=1000*np.einsum('ij,ij->',a,np.cross(b,c))/6
print('lumen L',litres,'shared faces',len(l))
assert 21<litres<22

from vtkmodules.vtkFiltersModeling import vtkCollisionDetectionFilter
from vtkmodules.vtkCommonTransforms import vtkTransform
from vtkmodules.vtkCommonDataModel import vtkPolyData,vtkCellArray
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray

def surface(tris):
    ix,local=np.unique(tris,return_inverse=True)
    pts=vtkPoints()
    pts.SetData(numpy_to_vtk((q[ix]-32000)*(np.array(m['hi'])-m['lo'])*1000/65535,deep=True))
    cells=vtkCellArray()
    cells.SetData(3,numpy_to_vtkIdTypeArray(local.ravel().astype(np.int64),deep=True))
    mesh=vtkPolyData()
    mesh.SetPoints(pts);mesh.SetPolys(cells)
    return mesh

def contacts(a,b):
    test=vtkCollisionDetectionFilter()
    for i,mesh in enumerate([a,b]):
        test.SetInputData(i,mesh)
        test.SetTransform(i,vtkTransform())
    test.SetCollisionModeToAllContacts()
    test.SetCellTolerance(0.)
    test.SetBoxTolerance(0.)
    test.Update()
    return test.GetNumberOfContacts()

inner=surface(lining)
for first in [3165,3197,3201]:
    leaves=[surface(f[ids[f[:,0]]==k]) for k in (first,first+1)]
    counts=[contacts(inner,leaf) for leaf in leaves]
    print('valve',first,'wall crossings',counts,'leaflet contacts',contacts(*leaves))
    assert counts==[0,0]
# Deliberately move a duplicate through a leaflet to detect a broken filter.
from vtkmodules.vtkFiltersGeneral import vtkTransformPolyDataFilter
shift=vtkTransform()
shift.Translate(.1,.1,.1)
moved=vtkTransformPolyDataFilter()
moved.SetTransform(shift)
moved.SetInputData(leaves[0])
moved.Update()
assert contacts(leaves[0],moved.GetOutput())>0
print('collision positive control passed')
