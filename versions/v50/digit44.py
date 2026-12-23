"""Hierarchical tissue labels in the incompressible digit reference domain.

The vessel dimensions represent mesovascular channels; unresolved microscopic
capillary exchange is homogenized in perfusion44.py. Not an empirical atlas.
"""
import numpy as np
import foot43 as f
# Material ids appended, with V43 ids kept stable.
NAMES=f.MATERIALS+['arterial wall','arterial blood','venous wall','venous blood',
  'transverse muscle','oblique muscle','nerve fascicle','mesovascular wall',
  'mesovascular blood','lymphatic wall','lymphatic fluid','sensory ganglion',
  'elastin-rich band','mucous gland']
COLORS=np.vstack([f.COLORS,[[161,60,72],[230,79,80],[55,105,145],[70,147,202],
 [190,84,86],[141,58,66],[232,195,90],[170,100,112],[221,120,128],
 [143,171,157],[113,205,186],[236,177,71],[201,174,132],[181,137,123]]]).astype(np.uint8)
AR,VE=(-.27,.20),(.27,.20)
ART_W,ART_R=.060,.042
VEI_W,VEI_R=.066,.047
LY=(-.22,-.27);LY_W,LY_R=.044,.032
BRANCH_RADIUS=.018

def reference_material(p):
    p=np.asarray(p,float);s,x,y=np.moveaxis(p,-1,0);t=np.clip(s/f.L,0,1)
    rad=f.R*(1-.65*t);u=x/rad;v=y/rad;q=np.hypot(u,v);a=np.arctan2(v,u)
    # central cord with connective sheath; transverse muscular core;
    # alternating longitudinal bundles separated by transverse septa.
    m=np.select([q<.095,q<.13,q<.19,q<.40,q<.73,q<.82,q<.88,q<.94,q<=1],
                [13,3,7,19,1,20,4,5,6],default=0)
    m=np.where((q>=.40)&(q<.73)&(np.cos(8*a)>.15),2,m)
    # opposing helical fascicle bands: a spatial orientation field, not
    # solved individual microscopic fibers
    m=np.where((q>=.73)&(q<.82)&(np.sin(8*a+14*np.pi*t)**2>.72),27,m)
    # Main blood and lymph conduits in reserved fascia channels.
    for (cx,cy),wall,inside,wo,ri in [
        (AR,15,16,ART_W,ART_R),(VE,17,18,VEI_W,VEI_R),(LY,24,25,LY_W,LY_R)]:
        d=np.hypot(u-cx,v-cy);m=np.where(d<wo,wall,m);m=np.where(d<ri,inside,m)
    # Eight longitudinal mesovascular collector channels in the muscle;
    # four peripheral intramuscular nerve branches.
    for k in range(8):
        theta=2*np.pi*(k+.5)/8
        d=np.hypot(u-.59*np.cos(theta),v-.59*np.sin(theta))
        m=np.where(d<.029,22,m);m=np.where(d<BRANCH_RADIUS,23,m)
    for k in range(4):
        theta=2*np.pi*k/4
        d=np.hypot(u-.50*np.cos(theta),v-.50*np.sin(theta))
        m=np.where(d<.025,21,m)
    # Repeated distal tactile ganglia and secretory patches. Actual receptors
    # are represented by local tissue domains rather than individual cells.
    sector=np.cos(6*a+np.pi/6)>.87
    periodic=np.cos(2*np.pi*12*t)>.9
    m=np.where((q>=.89)&(q<.94)&sector&periodic,26,m)
    m=np.where((q>=.94)&(q<=1)&sector&periodic,14,m)
    m=np.where((q>=.88)&(q<.94)&(np.cos(7*a)<-.96)&(np.sin(2*np.pi*9*t)>.85),28,m)
    return np.where((s>=-1e-10)&(s<=f.L+1e-10)&(q<=1+1e-10),m,0).astype(np.uint8)

def fiber_direction(p,kind='oblique',hand=1):
    """Unit vectors in tissue reference coordinates (axial, x, y)."""
    p=np.asarray(p,float);s,x,y=np.moveaxis(p,-1,0);theta=np.arctan2(y,x)
    if kind=='longitudinal':return np.stack((np.ones_like(s),s*0,s*0),axis=-1)
    if kind=='transverse':return np.stack((s*0,np.cos(theta),np.sin(theta)),axis=-1)
    if kind=='oblique':
        a=np.pi/4*hand;return np.stack((np.full_like(s,np.cos(a)),-np.sin(a)*np.sin(theta),np.sin(a)*np.cos(theta)),axis=-1)
    raise ValueError('fiber kind')

class Digit(f.Digit):
    def material(self,p):return reference_material(self.inverse(p))

class Foot(f.Foot):
    def __init__(self,controls=None,terrain=f.flat,lift=0.,origin=(0.,0.),load=0.):
        super().__init__(controls,terrain,lift,origin,load)
        self.digits=[Digit(j,d.u,terrain,lift,origin) for j,d in enumerate(self.digits)]

def sections():
    from PIL import Image,ImageDraw
    from pathlib import Path
    out=Path(__file__).with_name('models44');out.mkdir(exist_ok=True)
    for name,t in [('proximal',.08),('middle',.50),('tip',.92)]:
        r=f.R*(1-.65*t);u=np.linspace(-r*1.12,r*1.12,512);x,y=np.meshgrid(u,u)
        p=np.stack((np.full_like(x,t*f.L),x,y),axis=-1);im=Image.fromarray(COLORS[reference_material(p)])
        im.save(out/(name+'_digit_section.png'))
if __name__=='__main__':sections()
