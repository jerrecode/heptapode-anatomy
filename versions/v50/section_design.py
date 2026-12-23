"""Explicit disjoint proximal cross-section; SI units. Local design, not body integration."""
import numpy as np, json, resource
from PIL import Image
# Two opposing annular sectors, cortical ring, marrow, lateral service channels.
R=.40; bone=.17; marrow=.105; outer=.375; inner=.185
# sector half-angle: 60 degrees, around sagittal +/- y
half=np.pi/3
A=(outer**2-inner**2)*half
lever=2*np.sin(half)*(outer**3-inner**3)/(3*A)
# paired tendon circular sections in lateral corners of muscle-free sectors
tr=.036; tx=.285; ty=.095
# effective tendon couple: two tensile cables at positive y; negative pair for reverse
# use actual y lever, not radius proxy
Tarea=2*np.pi*tr**2

def material(x,y):
 x,y=np.broadcast_arrays(x,y);r=np.hypot(x,y);m=np.zeros(x.shape,np.uint8);m[r<R]=1;m[(r>=outer)&(r<R)]=2;m[r<bone]=3;m[r<marrow]=4
 a=np.arctan2(y,x);sector=(abs(np.cos(a))<=np.sin(half))&(r>=inner)&(r<outer)
 m[sector]=5
 for s in [-1,1]:
  for t in [-1,1]:m[(x-s*tx)**2+(y-t*ty)**2<tr**2]=6
 for s in [-1,1]:m[(x-s*.225)**2+y*y<.022**2]=7
 return m

def audit(load):
 if not np.isfinite(load) or load<0:raise ValueError('invalid load')
 moment=load*2.35*2
 active=A*250000*lever; passive=Tarea*20e6*ty
 I=np.pi/4*(bone**4-marrow**4); area=np.pi*(bone**2-marrow**2)
 return dict(load_N=load,design_moment_Nm=moment,active_capacity_Nm=active,passive_capacity_Nm=passive,combined_capacity_Nm=active+passive,capacity_ratio=(active+passive)/moment if moment else None,bone_nominal_stress_MPa=(2*load/area+moment*bone/I)/1e6)
if __name__=='__main__':
 n=800;u=np.linspace(-R,R,n);x,y=np.meshgrid(u,u);m=material(x,y);pix=(2*R/(n-1))**2
 areas={str(i):float((m==i).sum()*pix) for i in range(1,8)}
 # independently check raw tendon disks against bone, muscle, outer shell and one another
 centers=np.array([(s*tx,t*ty) for s in [-1,1] for t in [-1,1]])
 assert np.all(np.linalg.norm(centers,axis=1)-tr>bone)
 assert np.all(np.linalg.norm(centers,axis=1)+tr<outer)
 assert np.all(np.abs(centers[:,1])+tr < (np.abs(centers[:,0])-tr)/np.sqrt(3))
 assert min(np.linalg.norm(a-b) for i,a in enumerate(centers) for b in centers[i+1:])>2*tr
 assert abs(areas['5']-2*A)<.001
 assert abs(areas['6']-2*Tarea)<.001
 assert audit(0)['design_moment_Nm']==0
 try:audit(-1)
 except ValueError:pass
 else:raise AssertionError()
 palette=np.array([[16,21,28],[170,161,142],[130,119,107],[224,203,165],[166,108,97],[169,78,85],[238,224,187],[72,170,161]],np.uint8)
 Image.fromarray(palette[m]).save('proximal_section.png')
 report=dict(radius_m=R,muscle_area_each_m2=A,muscle_lever_m=lever,tendon_area_pair_m2=Tarea,tendon_lever_m=ty,sampled_areas_m2=areas,cases=[audit(v) for v in [7000,11135.25]],peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 json.dump(report,open('section_report.json','w'),indent=2);print(json.dumps(report,indent=2))
