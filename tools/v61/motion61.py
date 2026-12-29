from audit61 import *
xyz,labels=mesh(0)
a=np.frombuffer(raw,'u1',h['sizes'][2],offset[2]).reshape(4,-1).astype('int64')
x=a[0]+256*a[1]+65536*a[2]+16777216*a[3]
tri=np.cumsum((x>>1)^-(x&1)).reshape(-1,3)
ids=[j for j,t in enumerate(p) if re.match('^((Left|Right) (ventricle|atrium)|(Intake|Exhaust) sac [1-7])$',t[0])]
tri=tri[np.isin(labels[tri[:,0]],ids)]
ix,inv=np.unique(tri.ravel(),return_inverse=True)
q=xyz[ix];tri=inv.reshape(-1,3)
def normal(v):
 a,b,c=v[tri].transpose(1,0,2);return np.cross(b-a,c-a)
def smooth(a,b,x):
 t=np.clip((x-a)/(b-a),0,1);return t*t*(3-2*t)
N=normal(q);area=np.linalg.norm(N,axis=1);good=area>1e-12
lo=1;flips=0
from pump64 import motion
period,samples=motion()
for mode in (1,2,3):
 for t in np.arange(0,21,.25):
  d=q-[.035,.015,7.15];u=t/period%1*len(samples);w=smooth(-.08,.12,d[:,1])
  atr,vent=samples[int(u)]*(1-u%1)+samples[(int(u)+1)%len(samples)]*(u%1)
  wave=w*atr+(1-w)*vent
  y=q-(mode&1)*d*[.075,.055,.048]*(wave*(1-smooth(.24,.76,np.linalg.norm(d,axis=1))))[:,None]
  up=q[:,2]>=7;d=q.copy();d[:,2]-=5.94+2*up
  w=(1-smooth(.54,.96,abs(d[:,2])))*(1-smooth(.68,1.29,np.linalg.norm(d[:,:2],axis=1)))
  y+=(mode>1)*d*[.006,.006,.029]*(np.sin(t*.897598+up*np.pi)*w)[:,None]
  n=normal(y);flips+=np.sum((n[good]*N[good]).sum(1)<=0);lo=min(lo,(np.linalg.norm(n[good],axis=1)/area[good]).min())
print(len(ids),len(tri),good.sum(),flips,lo)
assert flips == 0 and lo > 0 and len(ids)==18
