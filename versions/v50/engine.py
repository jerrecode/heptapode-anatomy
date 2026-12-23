import base as b
import numpy as np
import time, json, resource
from PIL import Image
# Conservative bounding boxes, preserving original material priority.
P=b.P
bounds=[]
for p in P:
 if p['kind']=='ell':
  c=np.array(p['c']);r=np.array(p['r']);lo=c-r;hi=c+r
 else:
  a=np.array(p['a']);c=np.array(p['b']);r=p['r'];lo=np.minimum(a,c)-r;hi=np.maximum(a,c)+r
 bounds.append([lo,hi])
bounds=np.array(bounds)
# Spatial hash with conservative insertion; no dense volume.
cell=.25
index={}
for i,(lo,hi) in enumerate(bounds):
 a=np.floor(lo/cell).astype(int);z=np.floor(hi/cell).astype(int)
 for x in range(a[0],z[0]+1):
  for y in range(a[1],z[1]+1):
   for k in range(a[2],z[2]+1):index.setdefault((x,y,k),[]).append(i)
def sample(x,y,z):
 x,y,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float),np.asarray(z,float));shape=x.shape;x,y,z=[a.ravel() for a in (x,y,z)]
 dep=b.envelope(x,y,z);out=np.full(x.shape,b.I['connective'],np.uint8)
 coords=np.floor(np.column_stack((x,y,z))/cell).astype(int)
 keys,inv=np.unique(coords,axis=0,return_inverse=True)
 order=np.argsort(inv);cuts=np.searchsorted(inv[order],np.arange(len(keys)+1))
 for j,key in enumerate(keys):
  ids=order[cuts[j]:cuts[j+1]];ids=ids[dep[ids]>=0]
  if not len(ids):continue
  X,Y,Z=x[ids],y[ids],z[ids]
  for i in index.get(tuple(key),[]):
   p=P[i];lo,hi=bounds[i];mask=(X>=lo[0])&(X<=hi[0])&(Y>=lo[1])&(Y<=hi[1])&(Z>=lo[2])&(Z<=hi[2]);q=np.flatnonzero(mask)
   if not len(q):continue
   if p['kind']=='ell':
    a=p['c'];r=p['r'];inside=((X[q]-a[0])/r[0])**2+((Y[q]-a[1])/r[1])**2+((Z[q]-a[2])/r[2])**2<=1
   else:inside=b.segment_distance(X[q],Y[q],Z[q],p['a'],p['b'])<=p['r']
   out[ids[q[inside]]]=p['mat']
 s=np.where(z<2.7,.45,1.);out[dep<.045*s]=b.I['fascia'];out[dep<.035*s]=b.I['fat'];out[dep<.014*s]=b.I['dermis'];out[dep<.004*s]=b.I['skin'];out[dep<0]=0
 return out.reshape(shape)
def render(axis,at,n,path):
 if axis not in ('x','y','z') or not 16<=n<=4096:raise ValueError('axis or resolution')
 u=np.linspace(-3.2,3.2,n);v=np.linspace(10.1,-.1,n) if axis!='z' else u[::-1];rgb=np.array([tuple(bytes.fromhex(m['color'][1:])) for m in b.M],np.uint8);img=Image.new('RGB',(n,n))
 for k in range(0,n,16):
  x,y=np.meshgrid(u,v[k:k+16]);args=(x,at,y) if axis=='y' else (at,x,y) if axis=='x' else (x,y,at);img.paste(Image.fromarray(rgb[sample(*args)]),(0,k))
 img.save(path)
if __name__=='__main__':
 import argparse
 a=argparse.ArgumentParser();a.add_argument('--axis',default='y');a.add_argument('--at',type=float,default=0);a.add_argument('--resolution',type=int,default=512);a.add_argument('--output',default='section.png');v=a.parse_args();render(v.axis,v.at,v.resolution,v.output)
