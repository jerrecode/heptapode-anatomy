import radial64 as r
import numpy as np
from pathlib import Path
import json
s=Path('Genesis-V64-Oval.html').read_text()
def read(key):return np.array(json.JSONDecoder().raw_decode(s.split(key,1)[1])[0])
bands=read('const bands64=')
trace=read('const series=').reshape(-1,8)
u=np.cross(r.axis,[0,1,0])
u/=np.linalg.norm(u)
v=np.cross(r.axis,u)
d=r.xyz-r.center
w=1-np.clip((abs(d@r.axis)-.009)/.023,0,1)
w=w*w*(3-2*w)
tri=r.tri[(w[r.tri]>0).any(1)]
ix,t=np.unique(tri,return_inverse=True)
t=t.reshape(-1,3)
def normals(p):
    a,b,c=p[t].transpose(1,0,2)
    return np.cross(b-a,c-a)
d=d[ix];w=w[ix]
base=normals(d)
norm=(base*base).sum(1)
layer=np.select([r.ids[r.ix[ix]]==2945,r.ids[r.ix[ix]]==3025],[0,1],2)
minimum=1
for row in trace:
    k=row[3]/15.05-1
    volume=k*(bands[2,1]+bands[2,0]*k)
    a,b=bands.T
    gains=2*volume/(b+np.sqrt(b*b+4*a*volume))
    x=d+r.delta[ix]*gains[layer,None]
    stretch=np.exp(row[7]*w)
    y=x+np.outer((x@u)*(stretch-1),u)+np.outer((x@v)*(1/stretch-1),v)
    minimum=min(minimum,((normals(y)*base).sum(1)/norm).min())
print('frames, moving faces, min ratio',len(trace),len(t),minimum)
assert minimum>0
