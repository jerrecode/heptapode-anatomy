from inspect61 import *
import base64,zlib,numpy as np
data=s.split('id="data" type="text/plain">')[1].split('<')[0]
raw=bytearray(zlib.decompress(base64.b64decode(data)))
offset=np.cumsum([0]+h['sizes'])
def tree(i):
 t=h['groups'][['body','limb'][i]]['tree'];n=t['n'];k=i*7+3
 def get(a,b):return np.frombuffer(raw,'u1',n*b,offset[k+a]).reshape(b,-1).astype('i4')
 d=get(0,6);pos=np.cumsum((d[:3]+256*d[3:]).T,0)%65536
 q=get(2,3);q=q[0]+256*q[1]+65536*q[2];par=np.arange(n)-((q>>1)^-(q&1))
 v=get(3,2);ids=np.cumsum(v[0]+256*v[1])%65536
 return pos*(np.subtract(t['hi'],t['lo'])/65535)+t['lo'],par,ids
v,par,ids=tree(1)
def points(name):
 i=next(i for i,x in enumerate(p) if x[0]==name)
 return v[ids==i]
def gap(a,b):
 x,y=points(a),points(b)
 if not len(x)*len(y):return None
 return round(float(np.linalg.norm(x[:,None]-y,axis=2).min()*1000),3)
def mesh(g=1):
 t=h['groups'][['body','limb'][g]];k=7*g;n=t['nv']
 d=np.frombuffer(raw,'u1',6*n,offset[k]).reshape(6,-1).astype('i4')
 pos=np.cumsum((d[:3]+256*d[3:]).T,0)%65536
 return pos*(np.subtract(t['hi'],t['lo'])/65535)+t['lo'],np.frombuffer(raw,'<u2',n,offset[k+1])
