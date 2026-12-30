import radial64 as r
import numpy as np
from pathlib import Path
import json
s=Path('Genesis-V64-Contact.html').read_text()
def read(key):return np.array(json.JSONDecoder().raw_decode(s.split(key,1)[1])[0])
bands=read('const bands64=')
trace=np.vstack([x[0] for x in json.JSONDecoder().raw_decode(s.split('const seriesPinch=',1)[1])[0]])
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
peaks=set(trace[:,2].reshape(3,-1).max(1)[1:])
for row in trace:
    k=row[1]/15.05-1
    volume=k*(bands[2,1]+bands[2,0]*k)
    a,b=bands.T
    gains=2*volume/(b+np.sqrt(b*b+4*a*volume))
    x=d+r.delta[ix]*gains[layer,None]
    stretch=np.exp(row[2]*w)
    y=x+np.outer((x@u)*(stretch-1),u)+np.outer((x@v)*(1/stretch-1),v)
    dx=(d@u)/.01538
    pinch=np.minimum(1,(row[2]/.35)**3*np.exp(-3*dx**2)*w)
    shift=(y@v)*pinch*np.choose(layer,[.72,.86,1.])
    y-=np.outer(shift,v)
    if row[2] in peaks:
        peak=row[2];peaks.remove(peak)
        # A centroid strictly inside an opposite coplanar face proves local contact.
        plane=np.abs(y@v)<1e-10
        inside=(r.ids[r.ix[ix]]==3026)&plane
        faces=t[np.all(inside[t],axis=1)]
        coords=y@np.stack([u,r.axis],axis=1)
        side=(d@v)[faces].mean(1)
        top=coords[faces[side>0]].mean(1)
        bottom=coords[faces[side<0]]
        hits=0
        for face in bottom:
            weights=np.linalg.solve((face[1:]-face[0]).T,(top-face[0]).T)
            hits+=int(np.sum((weights.min(0)>1e-6)&(weights.sum(0)<1-1e-6)))
        print('peak eta',peak,'contact witnesses',hits)
        assert hits>0
    minimum=min(minimum,((normals(y)*base).sum(1)/norm).min())
print('frames, moving faces, min ratio',len(trace),len(t),minimum)
assert minimum>0
