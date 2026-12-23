"""Planar fixed-root multibody dynamics, seven independent radial instances. SI."""
import numpy as np, json, time, resource
import chain as c
from routing33 import center
D=np.diff(center(np.linspace(0,1,25))[:,[0,2]],axis=0)
L=np.linalg.norm(D,axis=1); mass=1050*np.pi*(.4*c.scale((np.arange(24)+.5)/24))**2*L
Jrot=np.tril(np.ones((24,23)),-1); inertia=mass*L**2/12
# derivative of each COM with respect to each joint, including centripetal acceleration
W=np.tril(np.ones((24,24)),-1)+np.eye(24)*.5

def terms(q,w,g=4.9):
 a=q@Jrot.T; ca=np.cos(a);sa=np.sin(a);x=ca*D[:,0]-sa*D[:,1];z=sa*D[:,0]+ca*D[:,1]
 v=np.stack((-z,x),axis=-1); d=np.stack((x,z),axis=-1)
 J=np.einsum('ij,bjk,jl->bikl',W,v,Jrot,optimize=True)
 M=np.einsum('bikl,i,bikm->blm',J,mass,J,optimize=True)+Jrot.T@(inertia[:,None]*Jrot)
 bias=-np.einsum('ij,bjk,bj->bik',W,d,(w@Jrot.T)**2,optimize=True)
 bias[:,:,1]+=g
 h=np.einsum('bikl,i,bik->bl',J,mass,bias,optimize=True)
 return M,h,J

def run(dt=.001,duration=.5,a=.63,b=.84,external=150,g=4.9):
 a,b,external=[np.broadcast_to(np.asarray(x,float),(7,)) for x in (a,b,external)]
 if not (0<dt<=.001 and dt<=duration<=2 and np.isfinite(g) and all(np.isfinite(x).all() for x in (a,b,external)) and np.all((0<=a)&(a<=1)&(0<=b)&(b<=1))):raise ValueError('invalid input')
 q=np.zeros((7,23));w=q.copy();trace=[];m=np.zeros_like(q);m[:,1]=external
 for j in range(round(duration/dt)):
  ramp=min(1,j*dt/.25);fa,fb=c.forces(q,a*ramp,b*ramp);M,h,_=terms(q,w,g)
  # compliant angular stops, no independent velocity clipping
  stop=2e5*(q-np.clip(q,-.12,.12))+2000*w*(abs(q)>.12)
  acc=np.linalg.solve(M+np.eye(23)*(dt*(c.D+2000*(abs(q)>.12))+dt**2*(c.K+2e5*(abs(q)>.12)))[:,None,:],((fa-fb)[:,None]*c.R-c.K*q-c.D*w+m*ramp-h-stop)[...,None])[...,0]
  w+=dt*acc;q+=dt*w
  if j%round(.01/dt)==0:trace.append(q.copy())
 return q,np.array(trace)
if __name__=='__main__':
 start=time.perf_counter();z=np.zeros((7,23));M,h,J=terms(z,z);assert np.min(np.linalg.eigvalsh(M))>0;assert np.allclose(M,M.transpose(0,2,1));assert np.allclose(terms(z,z,0)[1],0)
 q,tr=run();q2,tr2=run(.0005);assert np.isfinite(tr).all() and np.isfinite(tr2).all();zero,_=run(a=0,b=0,external=0,g=0);assert np.all(zero==0)
 p=c.skeleton(q2);rest=c.skeleton(z);err=np.max(abs(np.linalg.norm(np.diff(p,axis=1),axis=-1)-L));assert err<1e-12
 report=dict(limb_mass_kg=float(mass.sum()),min_eigenvalue=float(np.min(np.linalg.eigvalsh(M))),off_diagonal_fraction=float(np.linalg.norm(M[0]-np.diag(np.diag(M[0])))/np.linalg.norm(M[0])),peak_angle_deg=float(np.max(abs(tr2))*180/np.pi),transient_difference_deg=float(np.max(abs(tr-tr2))*180/np.pi),segment_error_m=float(err),tip_displacement_m=float(np.linalg.norm(p[0,-1]-rest[0,-1])),elapsed_s=time.perf_counter()-start,peak_rss_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 print(report);json.dump(report,open('coupled_report.json','w'),indent=2);np.savez_compressed('coupled_trace.npz',angles=tr2,positions=p)
