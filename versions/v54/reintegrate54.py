"""V54 shared historical limb geometry and dynamic state adapter. SI units."""
import numpy as np,json
from pathlib import Path
import sys
# Resolve the preserved baseline relative to this file, not the working directory.
BASELINE = Path(__file__).resolve().parents[1] / "v50"
if not (BASELINE / "joints.py").is_file():
    raise ImportError(f"Missing V50 baseline: {BASELINE}")
sys.path.insert(0, str(BASELINE))
import joints,chain,coupled,morph,closure,taper
from routing33 import center,frame
ROOT=Path(__file__).parent
ANGLES=np.deg2rad([-90,-40,10,60,120,170,220])

def rotate(p,i):
 c,s=np.cos(ANGLES[i]),np.sin(ANGLES[i]);x,y,z=np.moveaxis(p,-1,0);return np.stack((c*x-s*y,s*x+c*y,z+.22),-1)

def sweep(i,t,u,v,q=None):
 t,u,v=np.broadcast_arrays(t,u,v);p=joints.sweep(t,u,v)
 if q is not None:
  # Continuous transition across cartilage, rigid rotation elsewhere.
  for j in range(22,-1,-1):
   tj=(j+1)/24; pivot=center(tj);w=np.clip((t-tj+.005)/.01,0,1);a=q[j]*w*w*(3-2*w);d=p-pivot;c,s=np.cos(a),np.sin(a);p=pivot+np.stack((c*d[...,0]-s*d[...,2],d[...,1],s*d[...,0]+c*d[...,2]),-1)
 return rotate(p,i)

def section(t,n=160):
 x=(np.arange(n)+.5)*.8/n-.4;u,v=np.meshgrid(x,x);m=joints.labels(t,u,v);return u,v,m

def main():
 q,tr=coupled.run(duration=.1);q2,tr2=coupled.run(dt=.0005,duration=.1)
 t=np.linspace(.0001,.9999,2401);paths=[]
 for i in range(7):
  for u,v in [(.225,0),(-.225,0),(.075,.29),(-.075,.29),(.075,-.29),(-.075,-.29)]:
   paths.append(sweep(i,t,u,v,q[i]));assert np.isfinite(paths[-1]).all()
 assert np.all(joints.labels(t,.225,0)==10) and np.all(joints.labels(t,-.225,0)==11)
 # Sample exclusive material IDs and estimate volume by cross-section quadrature with sweep Jacobian.
 n=160;ts=(np.arange(240)+.5)/240;vol=np.zeros(12)
 for x in ts:
  u,v,m=section(x,n);speed=np.hypot(2.35,5.22*(1-x));s=joints.scale(x);k=2.35*5.22/speed**3
  weights=s*s*speed*(1-k*s*v)*(.8/n)**2/len(ts)
  vol+=np.bincount(m.ravel(),weights=weights.ravel(),minlength=12)
 vol[0]=0
 # Pairwise envelope clearance screening at equal longitudinal stations (not global).
 c=np.array([sweep(i,t,0,0) for i in range(7)]);r=.4*joints.scale(t);clear=min(float(np.min(np.linalg.norm(c[i]-c[j],axis=-1)-2*r)) for i in range(7) for j in range(i))
 report={'segments':168,'joints':161,'paths':len(paths),'limb_material_volume_m3':vol.tolist(),'limb_volume_m3':float(vol.sum()),'minimum_same_station_envelope_clearance_m':clear,'transient_angle_difference_rad':float(np.max(abs(tr-tr2))),'limitations':['root overlap unresolved','deformation not volume verified','fixed roots','no whole-body packing or physiology coupling']}
 np.savez_compressed(ROOT/'state54.npz',angles=tr2,paths=np.array(paths),t=t);(ROOT/'report54.json').write_text(json.dumps(report,indent=2));print(report)
if __name__=='__main__':main()
