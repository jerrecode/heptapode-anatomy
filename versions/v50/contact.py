"""Independent digit activation and unilateral ground contact, reduced order."""
import numpy as np
import integrated as i
import active_digits as a
import digits as d
import json, resource

def equilibrium(activation, height=.075, ground=0.):
    r=a.solve(*activation); st=r['stretch']; radius=d.R/np.sqrt(st)
    t=np.linspace(0,1,257)
    clearance=height-ground-radius*(1-.65*t)
    if clearance[0]<0: raise ValueError('root penetrates ground')
    # Exact minimum admissible bend for tapered circular sections, sampled plus tip.
    # For nonnegative root clearance, -clearance/t² is increasing on (0,1].
    lower=-clearance[-1]
    bend=max(r['bend'],lower)
    if bend>.12: raise ValueError('ground incompatible with deformation bounds')
    reaction=max(0.,2400*(bend+bend**3/.1**2)-180*(activation[2]-activation[3])) if bend>r['bend'] else 0.
    return dict(stretch=st,bend=bend,twist=r['twist']),reaction,float(np.min(clearance+bend*t*t))

class Organism(i.Organism):
    def __init__(self,activations,height=.075,ground=0.):
        activations=np.asarray(activations,float)
        if activations.shape!=(7,7,5): raise ValueError('expected 7 x 7 x 5 activations')
        self.instances=[];self.reactions=[]
        for j in range(7):
            for k in range(7):
                angle=2*np.pi*(j+k)/7;e=np.array([np.cos(angle),np.sin(angle),0]);f=np.array([-e[1],e[0],0]);o=np.array(i.p.h.f.centers[j]);o[2]=height;o+=.10*e
                kw,force,clearance=equilibrium(activations[j,k],height,ground)
                self.instances.append((o,e,f,kw,clearance));self.reactions.append(force)

if __name__=='__main__':
    rng=np.random.default_rng(42); minimum=1.; contacts=0
    for _ in range(1000):
        act=rng.random(5);act[4]=2*act[4]-1
        kw,f,c=equilibrium(act,height=.067,ground=.012);minimum=min(minimum,c);contacts+=f>0
    act=np.zeros((7,7,5));act[:,:,3]=1;act[:,:,0]=.2;act[0,::2,2]=.8
    org=Organism(act,height=.067,ground=.012);overlap=org.section('contact_section.png',z=.055,n=256)
    assert minimum>=-1e-12 and contacts>0
    assert len(org.instances)==49 and max(org.reactions)>0
    report=dict(random_cases=1000,contact_cases=int(contacts),min_clearance_m=minimum,individual_reactions_N=org.reactions,section_overlap_pixels=overlap,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    json.dump(report,open('contact_report.json','w'),indent=2);print(report)
