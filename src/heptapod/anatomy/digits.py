"""Volume-preserving terminal digit prototype, SI units. Local coordinates s,u,v."""
import numpy as np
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
