"""V23 local annular tissue field and coupled quasi-static contact/ink model. SI units."""
import numpy as np, json, resource
import hybrid as h
from pressure import capacity
from PIL import Image
b=h.b
# Shared geometric parameters for local material field and mechanical solver.
RO,RI,H,GAP=.145,.075,.025,.008
E=2e6; CORE=1e5; AREA=np.pi*(RO**2-RI**2)
def contact(load, inflation=0.):
 if not np.isfinite(load) or load<0 or not 0<=inflation<=1:raise ValueError('invalid load or inflation')
 # Strain stiffening; inflation is prescribed, not a hydraulic solver.
 def force(d):return AREA*E*(1+.5*inflation)*(d/H+2*(d/H)**3)+CORE*max(0,d-GAP)
 if load>force(.8*H):raise ValueError('outside calibrated strain domain')
 lo,hi=0.,.8*H
 for _ in range(55):
  mid=(lo+hi)/2
  if force(mid)<load:lo=mid
  else:hi=mid
 d=(lo+hi)/2 if load else 0.;core=CORE*max(0,d-GAP)
 return d,core,force(d)-load

def sample(x,y,z,load=0.,inflation=0.):
 x,y,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float),np.asarray(z,float));d,_,_=contact(load,inflation)
 # Local vertical compression map for the annular pad only. No global deformation.
 out=h.sample(x,y,z)
 for c in h.f.centers:
  r=np.hypot(x-c[0],y-c[1]); ann=(r>=RI)&(r<=RO); zz=z/(1-d/H)
  # Ring and pad intentionally occupy the existing foot envelope only.
  inside=h.f.envelope(x,y,z)>=0
  for low,high,mat in [(0.004,.012,'fat'),(.012,.025,'cartilage'),(.025,.038,'bone')]:
   mask=ann&inside&(zz>=low)&(zz<high)&(out==b.I['connective'])
   out=np.where(mask,b.I[mat],out)
  # Seven compliant swell pockets, only in unoccupied connective tissue.
  for k in range(7):
   a=k*2*np.pi/7; rr=.105; dx=x-c[0]-rr*np.cos(a);dy=y-c[1]-rr*np.sin(a)
   pocket=(dx/.018)**2+(dy/.018)**2+((zz-.020)/(.005*(1+.4*inflation)))**2<=1
   out=np.where(pocket&ann&inside&(out==b.I['connective']),b.I['hydraulic fluid'],out)
 return out

def simulate(load,dt=.001,duration=2.,activation=0.,inflation=0.):
 if not 0<dt<=.01 or duration<=0 or not 0<=activation<=1:raise ValueError('invalid settings')
 d,core,err=contact(load,inflation);cap=capacity('radial0.foot.ink reservoir');v=.7*cap;initial=v;emitted=0.;peak=0.
 # Unknown transmission fraction assumed 0.25; closed sphincter is ideal.
 external=.25*core/(np.pi*RI**2)
 for k in range(round(duration/dt)):
  a=activation if .5<=k*dt<1.5 else 0.;p=4000*v/cap+30000*a+external
  q=.65*np.pi*(.002*a)**2*np.sqrt(2*max(p,0)/1050);dv=min(v,q*dt);v-=dv;emitted+=dv;peak=max(peak,p)
 return dict(load_N=load,compression_mm=d*1000,core_N=core,force_error_N=err,transmitted_kPa=external/1000,peak_kPa=peak/1000,emitted_ml=emitted*1e6,balance_error_ml=(initial-v-emitted)*1e6)

def main():
 rows=[simulate(49000/n,activation=1) for n in range(1,8)];assert all(abs(r['force_error_N'])<1e-8 and abs(r['balance_error_ml'])<1e-7 for r in rows)
 assert simulate(49000)['emitted_ml']==0;assert contact(0)[0]==0
 assert contact(12250,1)[0]<contact(12250,0)[0]
 try:contact(-1);raise AssertionError()
 except ValueError:pass
 c=h.f.centers[0];u=np.linspace(-.17,.17,320);x,z=np.meshgrid(c[0]+u,np.linspace(.10,0,320));y=c[1];rgb=np.array([tuple(bytes.fromhex(m['color'][1:])) for m in b.M],np.uint8)
 for name,load in [('rest',0),('loaded',49000)]:
  arr=np.concatenate([sample(x[k:k+16],y,z[k:k+16],load) for k in range(0,320,16)]);Image.fromarray(rgb[arr]).save(name+'.png')
  if name=='rest':rest=arr
  else:changed=int(np.count_nonzero(rest!=arr))
 report=dict(cases=rows,changed_section_pixels=changed,closed_outlet_emission_ml=simulate(49000)['emitted_ml'],step_halving_difference_ml=abs(rows[0]['emitted_ml']-simulate(49000,dt=.0005,activation=1)['emitted_ml']),peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 json.dump(report,open('plantar_report.json','w'),indent=2);print(report)
if __name__=='__main__':main()
