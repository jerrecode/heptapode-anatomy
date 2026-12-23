"""Procedural swept joint domains, inverse map and continuous service lumens."""
import numpy as np,json,resource
from PIL import Image
from taper import design
from routing33 import center,frame
from tendon_opt import material
T,S,_=design()
P=(.075,.29,.065)
def scale(t):return np.interp(t,T,S)
def sweep(t,u,v):
 t,u,v=np.broadcast_arrays(t,u,v);return center(t)+scale(t)[...,None]*(u[...,None]*np.array([0,1,0])+v[...,None]*frame(t))
def inverse(x):
 x=np.asarray(x);lo=np.zeros(x.shape[:-1]);hi=np.ones_like(lo)
 for _ in range(40):
  t=(lo+hi)/2;c=center(t); tangent=np.stack((np.full_like(t,2.35),np.zeros_like(t),-5.22*(1-t)),axis=-1);f=np.sum((x-c)*tangent,axis=-1);lo=np.where(f>0,t,lo);hi=np.where(f>0,hi,t)
 t=(lo+hi)/2;d=x-center(t);return t,d[...,1]/scale(t),np.sum(d*frame(t),axis=-1)/scale(t)
def labels(t,u,v):
 t,u,v=np.broadcast_arrays(t,u,v);m=material(u,v,P);phase=(t*24)%1; joint=(phase<.12)|(phase>.88);m[joint&((m==3)|(m==4))]=8
 # service channels: explicit wall and lumen, separated from tendon domains
 for sign in [-1,1]:
  q=np.hypot(u-sign*.225,v);m[q<.022]=9;m[q<.014]=10 if sign==1 else 11
 # cartilage guide rings around tendon sheaths at joint stations
 for a in [-1,1]:
  for b in [-1,1]:
   q=np.hypot(u-a*.075,v-b*.29);m[joint&(q>=.065)&(q<.073)]=8
 return np.where((t>=0)&(t<=1),m,0)
if __name__=='__main__':
 rng=np.random.default_rng(42);t=rng.uniform(.001,.999,20000);u=rng.uniform(-.2,.2,len(t));v=rng.uniform(-.2,.2,len(t));tt,uu,vv=inverse(sweep(t,u,v));err=float(np.max(abs(np.stack([tt-t,uu-u,vv-v]))));assert err<1e-8
 t=np.linspace(.0001,.9999,2401);assert np.all(labels(t,.225,0)==10);assert np.all(labels(t,-.225,0)==11);assert np.all(labels(t,.075,.29)==6);assert np.all(labels(t,0,0)[(t*24%1)<.12]==8)
 palette=np.array([[16,21,28],[170,161,142],[130,119,107],[224,203,165],[166,108,97],[169,78,85],[238,224,187],[72,170,161],[216,181,104],[80,130,130],[65,40,85],[45,150,170]],np.uint8)
 x,y=np.meshgrid(np.linspace(-.4,.4,640),np.linspace(.4,-.4,640));Image.fromarray(palette[labels(12/24,x,y)]).save('joint_section.png')
 t,v=np.meshgrid(np.linspace(0,1,1200),np.linspace(.4,-.4,320));Image.fromarray(palette[labels(t,np.full_like(t,.075),v/scale(t))]).save('longitudinal.png')
 r=dict(inverse_error=err,random_points=20000,stations=2401,joints=23,peak_rss_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024);json.dump(r,open('joint_report.json','w'),indent=2);print(r)
