"""Local sagittal joint dynamics with antagonistic tensile actuators, SI units."""
import numpy as np,json,resource
from joints import scale,labels
from routing33 import center,frame
from PIL import Image
# Joint at 2/24, close to the last inspected position.
t0=2/24;s=float(scale(t0));r=.29*s;I=12.;K=18000*s**3;D=900*s**3;limit=.12;cap=4269.654656*s**3/r
# Series elastic muscle-tendon actuator: shortening generates tension, never compression.
k=cap/.035

def torque(q,a,b):
 f=np.clip(k*np.array([.035*a-r*q,.035*b+r*q]),0,cap)
 return r*(f[0]-f[1]),f

def run(a=.7,b=.15,external=0,dt=.0005,duration=2):
 if not (0<=a<=1 and 0<=b<=1 and 0<dt<=.001 and duration>0):raise ValueError('invalid input')
 q=w=0.;trace=[]
 for i in range(round(duration/dt)):
  t=i*dt; ramp=min(1,t/.25);m,f=torque(q,a*ramp,b*ramp);w+=dt*(m-K*q-D*w+external)/I;q+=dt*w
  if abs(q)>limit:q=np.clip(q,-limit,limit);w=0.
  if i%max(1,round(.01/dt))==0:trace.append([t,q,w,*f])
 return q,np.array(trace)
# Smooth localized bending map: rigid rotation distal to joint, gradual rotation through cartilage.
def deform(t,u,v,q):
 from joints import sweep
 t=np.asarray(t);p=sweep(t,u,v);o=center(t0);h=np.clip((t-t0+.005)/.01,0,1);ang=q*h*h*(3-2*h);d=p-o;c=np.cos(ang);sn=np.sin(ang);return o+np.stack((c*d[...,0]-sn*d[...,2],d[...,1],sn*d[...,0]+c*d[...,2]),axis=-1)
if __name__=='__main__':
 q,tr=run();q2,_=run(dt=.00025);qr,_=run(.15,.7);q0,_=run(0,0);assert abs(q-q2)<1e-5 and abs(q+qr)<1e-10 and q0==0
 assert np.all(tr[:,3:]>=0) and np.all(tr[:,3:]<=cap+1e-9)
 t=np.linspace(0,1,1001);p=deform(t,0,0,q);p0=center(t);assert np.allclose(p[t<t0-.005],p0[t<t0-.005]);assert np.allclose(np.linalg.norm(p[t>t0+.005]-center(t0),axis=1),np.linalg.norm(p0[t>t0+.005]-center(t0),axis=1))
 report=dict(joint=t0,angle_deg=float(np.degrees(q)),step_difference_rad=float(abs(q-q2)),reverse_angle_deg=float(np.degrees(qr)),tip_displacement_m=float(np.linalg.norm(p[-1]-p0[-1])),peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,actuator_cap_N=cap,final_tensions_N=tr[-1,3:].tolist());print(report);json.dump(report,open('actuation_report.json','w'),indent=2);np.savetxt('trace.csv',tr,delimiter=',',header='time_s,angle_rad,velocity_rad_s,tension_a_N,tension_b_N',comments='')
