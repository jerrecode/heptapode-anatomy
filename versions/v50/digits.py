"""Volume-preserving terminal digit prototype, SI units. Local coordinates s,u,v."""
import numpy as np, json, resource
from PIL import Image
L=.28; R=.046
# Stretch, shear bending, twist; exact determinant one. Not a force equilibrium solver.
def deform(p,stretch=1.,bend=0.,twist=0.):
 if not .65<=stretch<=1.5: raise ValueError('stretch outside domain')
 s,u,v=np.asarray(p,float).T; a=twist*s/L; k=stretch**-.5
 return np.stack((stretch*s,k*(u*np.cos(a)-v*np.sin(a)),k*(u*np.sin(a)+v*np.cos(a))+bend*(s/L)**2),axis=-1)
def inverse(p,stretch=1.,bend=0.,twist=0.):
 x,y,z=np.asarray(p,float).T;s=x/stretch;a=twist*s/L;z=z-bend*(s/L)**2;k=stretch**.5
 return np.stack((s,k*(y*np.cos(a)+z*np.sin(a)),k*(-y*np.sin(a)+z*np.cos(a))),axis=-1)
def material(p):
 s,u,v=np.asarray(p).T;r=np.hypot(u,v);rad=R*(1-.65*np.clip(s/L,0,1));q=r/rad;angle=np.arctan2(v,u)
 out=np.where(q<.18,7,np.where(q<.42,3,np.where(q<.76,2,np.where(q<.87,4,np.where(q<.95,5,6)))))
 out=np.where((q>.42)&(q<.76)&(np.cos(6*angle)> .7),1,out)
 return np.where((s>=0)&(s<=L)&(q<=1),out,0)
# 49 local instances, each with independently settable activation parameters.
def world(j,k,p,stretch=1.,bend=0.,twist=0.):
 a=j*2*np.pi/7;t=a+k*2*np.pi/7;c=np.array([2.67*np.cos(a),2.67*np.sin(a),.075]);e=np.array([np.cos(t),np.sin(t),0]);f=np.array([-np.sin(t),np.cos(t),0]);q=deform(p,stretch,bend,twist)
 return c+.10*e+q[...,0,None]*e+q[...,1,None]*f+q[...,2,None]*np.array([0,0,1])
def main():
 rng=np.random.default_rng(42);p=rng.uniform([0,-R,-R],[L,R,R],(10000,3));err=0.;deterr=0.
 for st in [.65,1,1.5]:
  for bend in [-.04,0,.12]:
   for tw in [-1,0,1]:
    q=deform(p,st,bend,tw);err=max(err,float(np.max(abs(inverse(q,st,bend,tw)-p))))
    h=1e-6;J=np.stack([(deform(p[:100]+np.eye(3)[i]*h,st,bend,tw)-deform(p[:100]-np.eye(3)[i]*h,st,bend,tw))/(2*h) for i in range(3)],axis=-1);deterr=max(deterr,float(np.max(abs(np.linalg.det(J)-1))))
 assert err<1e-12 and deterr<1e-8
 roots=np.array([world(j,k,[[0,0,0]])[0] for j in range(7) for k in range(7)]);assert len(np.unique(roots,axis=0))==49
 palette=np.array([[245,245,245],[155,65,75],[188,91,92],[121,67,86],[166,112,95],[218,183,110],[112,96,81],[225,209,170]],np.uint8)
 x,z=np.meshgrid(np.linspace(-.01,.44,640),np.linspace(.20,-.06,360));q=np.stack((x,np.zeros_like(x),z),axis=-1).reshape(-1,3)
 for name,st,bend,tw in [('rest_digit',1,0,0),('flexed_digit',1.25,.12,.8)]:
  Image.fromarray(palette[material(inverse(q,st,bend,tw))].reshape(360,640,3)).save(name+'.png')
 report=dict(instances=49,parameter_cases=27,roundtrip_points=270000,max_inverse_error_m=err,max_jacobian_error=deterr,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024);json.dump(report,open('digits_report.json','w'),indent=2);print(report)
if __name__=='__main__':main()
