"""Optimize disjoint circular tendon placement and integrate actual remaining muscle area."""
import numpy as np,json,resource,time
from PIL import Image
from section_design import R,bone,marrow,outer,inner,half,A,lever,tr,tx,ty
# Four symmetric tendons; muscle sectors are carved around tendon sheaths.
def evaluate(x,y,r):
    if np.hypot(x,y)+r+.008>outer or np.hypot(x,y)-r-.008<bone or min(x,y)<r+.008:return None
    if np.hypot(x-.225,y)<r+.030:return None
    # conservative subtract entire two sheath disks from positive muscle sector
    muscle=max(0,A*lever-2*np.pi*(r+.008)**2*y)
    return 250000*muscle+2*np.pi*r*r*20e6*y

def material(x,y,p):
    a,b,r=p; x,y=np.broadcast_arrays(x,y);d=np.hypot(x,y);m=np.zeros(x.shape,np.uint8);m[d<R]=1;m[(d>=outer)&(d<R)]=2;m[d<bone]=3;m[d<marrow]=4
    m[(abs(x)<=np.sqrt(3)*abs(y))&(d>=inner)&(d<outer)]=5
    for s in [-1,1]:
        for t in [-1,1]:
            q=np.hypot(x-s*a,y-t*b);m[q<r+.008]=1;m[q<r]=6
        m[np.hypot(x-s*.225,y)<.022]=7
    return m
if __name__=='__main__':
    start=time.perf_counter();best=(-1,None);count=0
    for x in np.linspace(.05,.29,49):
        for y in np.linspace(.06,.32,53):
            for r in np.linspace(.036,.065,30):
                v=evaluate(x,y,r)
                if v is not None:
                    count+=1
                    if v>best[0]:best=(v,(float(x),float(y),float(r)))
    p=best[1];assert p is not None
    n=1000;u=(np.arange(n)+.5)*2*R/n-R;x,y=np.meshgrid(u,u);m=material(x,y,p);pixel=(2*R/n)**2
    active=float(np.sum(y[(m==5)&(y>0)])*pixel*250000);passive=float(np.sum(y[(m==6)&(y>0)])*pixel*20e6)
    assert active+passive>=best[0]*.99
    assert abs(np.sum(m==6)*pixel-4*np.pi*p[2]**2)<.0002
    palette=np.array([[16,21,28],[170,161,142],[130,119,107],[224,203,165],[166,108,97],[169,78,85],[238,224,187],[72,170,161]],np.uint8);Image.fromarray(palette[m]).save('optimized_section.png')
    baseline=A*250000*lever+2*np.pi*tr**2*20e6*ty;target=11135.25*2.35*2
    report=dict(feasible_candidates=count,position_m=p,baseline_Nm=baseline,active_Nm=active,passive_Nm=passive,total_Nm=active+passive,target_Nm=target,minimum_scaled_diameter_m=.8*(target/(active+passive))**(1/3),elapsed_s=time.perf_counter()-start,peak_rss_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    json.dump(report,open('tendon_report.json','w'),indent=2);print(report)
