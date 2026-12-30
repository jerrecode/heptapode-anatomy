"""Decode the final atlas as WebGL does and weld rendering seams by position."""
import json,base64,zlib
from pathlib import Path
import numpy as np
s=Path('Genesis-V63-Fused.html').read_text()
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
