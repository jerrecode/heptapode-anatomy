"""Conservative 3D seven-digit geometry and plantar physiology, SI units.

Geometry is an analytic, volume-preserving kinematic model, not FEM. Closed
digits extend distally away from the limb. Local
+z points toward the limb. A closed bundle needs synchronized length controls.
"""
from heptapod.paths import read_baseline_json
from dataclasses import dataclass
import numpy as np
from functools import lru_cache

N=7; A=np.pi/N; TA=np.tan(A); C=.5; L=.78; R=.105
ROOT=.32; HUB=.36; RO=.30; RI=.14; H=.055; E=3e6; GAP=.018; KC=8e4
AREA=np.pi*(RO**2-RI**2); K=AREA*E/H
BETA=np.arctan2(np.sin(A),np.cos(A)-C)
CAP=4*np.pi/3*.050*.050*.024
DENSITY=1050.; VOLUME=np.pi*R**2*L*(1-.65+.65**2/3)
# Distinct local material labels. Geometry and visualization share these IDs.
MATERIALS=['outside','muscle','longitudinal muscle','fascia','dermis','fat','skin','tendon',
           'cartilage','bone-like support','ink wall','ink','valve','nerve','sensory epithelium']
COLORS=np.array([[19,24,32],[174,75,79],[195,104,97],[220,203,177],[180,138,117],
 [216,177,104],[112,99,87],[240,221,167],[110,174,183],[220,208,175],
 [126,93,135],[50,32,63],[209,140,151],[224,191,83],[131,167,134]],np.uint8)

def sector_r(a):
    x,y=np.cos(a),np.sin(a)
    circle=-C*x+np.sqrt(1-C*C*y*y)
    den=abs(y)*np.cos(A)-x*np.sin(A)
    return np.minimum(circle,np.divide(C*np.sin(A),den,out=np.full_like(den,np.inf),where=den>0))

def point(a):
    r=sector_r(np.asarray(a));return np.stack((r*np.cos(a),r*np.sin(a)),axis=-1)

def cross(a,b):return a[...,0]*b[...,1]-a[...,1]*b[...,0]
def arc_area(a,b):
    # Green's theorem in coordinates centered at the ray origin.
    pa,pb=point(a),point(b)
    fa=np.arctan2(pa[...,1],pa[...,0]+C);fb=np.arctan2(pb[...,1],pb[...,0]+C)
    return .5*((fb-fa)-C*(pb[...,1]-pa[...,1]))
P0=point(0.); P1=point(BETA); P2=point(np.pi); P3=point(2*np.pi-BETA)
S1=arc_area(0.,BETA); S2=S1+.5*cross(P1,P2); S3=S2+.5*cross(P2,P3)
def sector_area(a):
    a=np.asarray(a);p=point(a)
    return np.select([a<=BETA,a<=np.pi,a<=2*np.pi-BETA],
       [arc_area(0.,a),S1+.5*cross(P1,p),S2+.5*cross(P2,p)],
       default=S3+arc_area(2*np.pi-BETA,a))
def area(a,c):return (1-c)*a/(2*N)+c*sector_area(a)
def radius(a,c):return np.sqrt((1-c)/N+c*sector_r(a)**2)
def angle(v,c):
    # Monotone analytic area law; table provides initial bracket; Newton
    # refinement is safeguarded inside it. Inverse error independent of mesh.
    table,values=lookup(c)
    target=np.asarray(v)*np.pi/N
    j=np.clip(np.searchsorted(values,target,side='right')-1,0,len(table)-2)
    lo,hi=table[j],table[j+1]
    a=lo+(hi-lo)*(target-values[j])/(values[j+1]-values[j])
    for _ in range(3):
        a=np.clip(a-(area(a,c)-target)/(.5*radius(a,c)**2),lo,hi)
    return a
@lru_cache(maxsize=32)
def lookup(c):
    a=np.unique(np.r_[np.linspace(0,2*np.pi,2049),BETA,np.pi,2*np.pi-BETA])
    return a,area(a,c)

@dataclass(frozen=True)
class Control:
    closure:float=0.
    stretch:float=1.
    flatten:float=1.
    def __post_init__(self):
        if not (np.isfinite([self.closure,self.stretch,self.flatten]).all() and
                0<=self.closure<=1 and .7<=self.stretch<=1.4 and .75<=self.flatten<=1.3):
            raise ValueError('control outside modeled domain')
    @property
    def f(self):return 1+(1-self.closure)*(self.flatten-1)

def flat(x,y):return np.zeros_like(x+y)
def uneven(x,y):return .035*np.sin(4*x)*np.cos(3*y)+.015*np.cos(5*y)

@lru_cache(maxsize=256)
def root_offset(u):
    c=u.closure;th=np.pi/2*(1-c);f=u.f
    if c==1:return 0.
    a=np.linspace(0,2*np.pi,8193);r=radius(a,c)
    # Radial translation keeps all transverse shapes in independent wedges.
    # Margin is a sampled geometric safeguard, not a proof over all controls.
    required=np.sqrt(N)*R/np.sqrt(u.stretch)*max(0.,float(np.max(abs(r*np.sin(a))/(f*TA)-np.cos(th)*f*(C+r*np.cos(a)))))
    return max(ROOT*(1-c),required+1e-4*(1-c))

class Digit:
    def __init__(self,j,control=Control(),terrain=flat,lift=0.,origin=(0.,0.)):
        if not 0<=j<N:raise ValueError('digit index')
        self.j=j;self.u=control;self.terrain=terrain;self.lift=float(lift);self.origin=np.array(origin,float)
        self.phi=j*2*np.pi/N; self.ca=np.cos(self.phi); self.sa=np.sin(self.phi)
        self.theta=(1-control.closure)*np.pi/2; self.ct=np.cos(self.theta);self.st=np.sin(self.theta);self.root=root_offset(control)
    def worldxy(self,x,y):
        return self.origin[0]+self.ca*x-self.sa*y,self.origin[1]+self.sa*x+self.ca*y
    def shear(self,x,y):
        # Only the fully spread endpoint has exact sole-to-terrain contact.
        # For intermediate phases this is a continuous extension of the shear.
        u=self.u; t=np.clip((x-self.root)/(L*u.stretch),0,1);rad=R*(1-.65*t)/np.sqrt(u.stretch)
        hx=-u.f*(C*np.sqrt(N)*rad-np.sqrt(np.maximum(0.,rad**2-(y*u.f)**2)))
        X,Y=self.worldxy(x,y)
        return self.lift+u.closure*.07+(1-u.closure)*(hx+self.terrain(X,Y))
    def from_area(self,t,q,v):
        t,q,v=np.broadcast_arrays(t,q,v); u=self.u
        th=angle(v,u.closure);r=radius(th,u.closure)*np.sqrt(q)
        scale=np.sqrt(N)*R*(1-.65*t)/np.sqrt(u.stretch)
        a=scale*(C+r*np.cos(th))*u.f;b=scale*r*np.sin(th)/u.f;z=L*t*u.stretch
        x=self.root+self.ct*a+self.st*z;y=-b;zz=self.st*a-self.ct*z+self.shear(x,y)
        X,Y=self.worldxy(x,y);return np.stack((X,Y,zz),axis=-1)
    def forward(self,p):
        p=np.asarray(p,float);s,x,y=np.moveaxis(p,-1,0);t=s/L;rad=R*(1-.65*t)
        q=(x*x+y*y)/(rad*rad);v=np.mod(np.arctan2(y,x),2*np.pi)/(2*np.pi)
        return self.from_area(t,q,v)
    def inverse(self,p):
        X,Y,Z=np.moveaxis(np.asarray(p,float),-1,0);X=X-self.origin[0];Y=Y-self.origin[1]
        x=self.ca*X+self.sa*Y;y=-self.sa*X+self.ca*Y;zz=Z-self.shear(x,y);x=x-self.root
        a=self.ct*x+self.st*zz;z=self.st*x-self.ct*zz;u=self.u;t=z/(L*u.stretch)
        scale=np.sqrt(N)*R*(1-.65*np.clip(t,0,1))/np.sqrt(u.stretch)
        a=a/(scale*u.f)-C;b=-y*u.f/scale
        th=np.mod(np.arctan2(b,a),2*np.pi);q=(a*a+b*b)/radius(th,u.closure)**2
        v=area(th,u.closure)*N/np.pi;rr=np.sqrt(q)*R*(1-.65*np.clip(t,0,1))
        return np.stack((t*L,rr*np.cos(2*np.pi*v),rr*np.sin(2*np.pi*v)),axis=-1)
    def material(self,p):
        s,x,y=np.moveaxis(self.inverse(p),-1,0);t=s/L;rad=R*(1-.65*np.clip(t,0,1));q=np.hypot(x,y)/rad
        a=np.arctan2(y,x)
        m=np.select([q<.12,q<.20,q<.40,q<.73,q<.84,q<.94,q<=1],
                    [13,7,3,1,4,5,6],default=0)
        m=np.where((q>=.40)&(q<.73)&(np.cos(6*a)>.55),2,m)
        m=np.where((q>.94)&(q<=1)&(np.cos(7*a)>.85),14,m)
        return np.where((t>=-1e-9)&(t<=1+1e-9)&(q<=1+1e-9),m,0).astype(np.uint8)
    def surface(self,n=33,k=64):
        t,v=np.meshgrid(np.linspace(0,1,n),np.arange(k)/k,indexing='ij')
        return self.from_area(t,np.ones_like(t),v)

def support(load,transmission=0.001):
    if not (np.isfinite([load,transmission]).all() and load>=0 and 0<=transmission<=1):raise ValueError('load')
    d=load/K if load<=K*GAP else (load+KC*GAP)/(K+KC)
    if d>H*.5:raise ValueError('outside support calibration domain')
    core=KC*max(0,d-GAP);ring=K*d
    return dict(load_N=load,compression_m=d,ring_N=ring,core_N=core,
        margin_m=GAP-d,external_pressure_Pa=(core+transmission*ring)/(np.pi*RI**2))

def hub_material(p,load=0,terrain=flat,origin=(0.,0.)):
    X,Y,Z=np.moveaxis(np.asarray(p,float),-1,0);x=X-origin[0];y=Y-origin[1]
    z=Z-terrain(X,Y);r=np.hypot(x,y);d=support(load)['compression_m'];h=H-d
    # Protected recessed reservoir, separated from ring by compliant tissue
    # and direct support paths. Local feed enters from above.
    m=np.where((r<=HUB)&(z>=.02)&(z<=.21),3,0)
    m=np.where((r<=HUB)&(r>HUB-.015)&(z>=.02)&(z<=.21),6,m)
    ring=(r>=RI)&(r<=RO)
    m=np.where(ring&(z>=0)&(z<h*.36),5,m)
    m=np.where(ring&(z>=h*.36)&(z<h),8,m)
    m=np.where(ring&(z>=h)&(z<.16),9,m)
    m=np.where((r<RO)&(r>=.075)&(z>=.16)&(z<.19),9,m)
    outer=(x/.058)**2+(y/.058)**2+((z-.105)/.032)**2<=1
    inner=(x/.050)**2+(y/.050)**2+((z-.105)/.024)**2<=1
    m=np.where(outer,10,m);m=np.where(inner,11,m)
    m=np.where((r<=.014)&(z>=.025)&(z<=.105),10,m)
    m=np.where((r<=.008)&(z>=.025)&(z<=.105),11,m)
    m=np.where((r<=.012)&(z>=.025)&(z<=.03),12,m)
    m=np.where((r<=.013)&(z>=.105)&(z<=.21),10,m)
    m=np.where((r<=.006)&(z>=.105)&(z<=.21),11,m)
    # Recessed central outlet; no load-bearing sole at the center.
    return m.astype(np.uint8)

class Foot:
    def __init__(self,controls=None,terrain=flat,lift=0.,origin=(0.,0.),load=0.):
        if controls is None:controls=[Control()]*N
        if len(controls)!=N:raise ValueError('seven controls required')
        if all(u.closure==1 for u in controls) and len({u.stretch for u in controls})!=1:
            raise ValueError('sealed bundle requires coordinated length')
        self.digits=[Digit(j,c,terrain,lift,origin) for j,c in enumerate(controls)]
        self.terrain=terrain;self.origin=origin;self.load=load;self.lift=lift;support(load)
    def material_bruteforce(self,p):
        p=np.asarray(p,float);m=hub_material(p-[0,0,self.lift],self.load,self.terrain,self.origin)
        owner=np.zeros(m.shape,np.uint8);hits=np.zeros_like(owner)
        for j,d in enumerate(self.digits):
            a=d.material(p);hit=a>0;hits+=hit;owner=np.where(hit & (owner==0),j+1,owner)
            m=np.where(hit&(m==0),a,m)
        return m,owner,hits
    def material(self,p):
        """Angular broad phase. Exact boundary points check adjacent domains."""
        p=np.asarray(p,float);shape=p.shape[:-1];pts=p.reshape(-1,3)
        m=hub_material(pts-[0,0,self.lift],self.load,self.terrain,self.origin)
        owner=np.zeros(len(pts),np.uint8);hits=np.zeros_like(owner)
        xy=pts[:,:2]-self.origin;angle0=np.arctan2(xy[:,1],xy[:,0])
        idx=np.floor(np.mod(angle0+A,2*np.pi)/(2*A)).astype(int)
        frac=np.mod(angle0+A,2*A);seam=(np.minimum(frac,2*A-frac)*np.linalg.norm(xy,axis=1)<1e-8)
        for j,d in enumerate(self.digits):
            ids=np.flatnonzero((idx==j)|seam)
            if not len(ids):continue
            v=d.material(pts[ids]);hit=v>0;ii=ids[hit];hits[ii]+=1
            owner[ii]=np.where(owner[ii]==0,j+1,owner[ii])
            m[ii]=np.where(m[ii]==0,v[hit],m[ii])
        return m.reshape(shape),owner.reshape(shape),hits.reshape(shape)

def static_loads(mass=10000.,gravity=4.9,com=(0.,0.),enabled=None,height=None):
    """Rigid body on unilateral linear annular springs, with center stops."""
    phi=np.arange(N)*2*np.pi/N;xy=2.67*np.column_stack((np.cos(phi),np.sin(phi)))
    enabled=np.ones(N,bool) if enabled is None else np.asarray(enabled,bool)
    height=np.zeros(N) if height is None else np.asarray(height,float)
    if enabled.shape!=(N,) or height.shape!=(N,) or not np.isfinite(np.r_[mass,gravity,com,height]).all() or mass<=0 or gravity<=0:raise ValueError('inputs')
    B=np.column_stack((np.ones(N),xy));A0=B[enabled];h=height[enabled];target=mass*gravity*np.r_[1.,com]
    if np.linalg.matrix_rank(A0)<3:raise ValueError('insufficient supports')
    pose=np.array([.002,0,0])
    def eval(q):
        raw=A0@q+h;d=np.maximum(raw,0);force=K*d+KC*np.maximum(d-GAP,0)
        tangent=(raw>0)*(K+KC*(d>GAP));energy=np.sum(.5*K*d*d+.5*KC*np.maximum(d-GAP,0)**2)-target@q
        return d,force,tangent,energy
    for _ in range(80):
        d,f,k,e=eval(pose);res=A0.T@f-target
        if np.max(abs(res))<1e-6:break
        step=np.linalg.lstsq(A0.T@(k[:,None]*A0)+np.eye(3)*1e-4,-res,rcond=None)[0]
        alpha=1.
        for _ in range(60):
            if eval(pose+alpha*step)[3]<=e+1e-4*alpha*(res@step):break
            alpha*=.5
        pose+=alpha*step
        if np.linalg.norm(pose)>2:raise ValueError('unsupported configuration')
    else:raise ValueError('no equilibrium')
    loads=np.zeros(N);loads[enabled]=f
    for load in loads:support(load)
    return loads,res

def supply_lengths(*, baseline_dir=None):
    """Centerlines from the repaired axial manifold and legacy limb routing."""
    routes=read_baseline_json('central_routes.json', baseline_dir)
    lengths=[]
    for j,route in enumerate(routes):
        a=j*2*np.pi/N;er=np.array([np.cos(a),np.sin(a),0]);et=np.array([-np.sin(a),np.cos(a),0])
        points=[np.array(p) for p in route];points.append(points[-1]+.105*et)
        for t in np.linspace(0,1,25):
            p=(.32+2.35*t)*er+np.array([0,0,2.78*(1-t)**.85+.17*t])+.105*(1-.45*t)*et
            points.append(p)
        points.append(2.67*er+[0,0,.105])
        lengths.append(np.linalg.norm(np.diff(points,axis=0),axis=-1).sum())
    return np.array(lengths)
def ink(loads,activation,duration=3.,dt=.002,transmission=.001, *, baseline_dir=None):
    """Central supply, local reservoir, active outlet and one-way refill."""
    loads=np.asarray(loads,float);activation=np.asarray(activation,float)
    if loads.shape!=(N,) or activation.shape!=(N,) or not np.isfinite(activation).all() or np.any((activation<0)|(activation>1)) or not(0<dt<=.01 and dt<=duration<=60):raise ValueError('controls')
    ext=np.array([support(x,transmission)['external_pressure_Pa'] for x in loads])
    central_cap=4*np.pi/3*.068*.068*.093;central=.7*central_cap;local=np.full(N,.7*CAP);initial=central+local.sum()
    produced=0.;emitted=np.zeros(N);lengths=supply_lengths(baseline_dir=baseline_dir);resistance=8*.02*lengths/(np.pi*.006**4)
    for k in range(round(duration/dt)):
        a=activation if .5<=k*dt<1.5 else np.zeros(N)
        prod=min(2e-6*dt,central_cap-central);central+=prod;produced+=prod
        pc=2000+8000*central/central_cap;p=4000*local/CAP+30000*a+ext
        refill=np.minimum(np.maximum(pc+1050*4.9*(2.965-.105)-p-1000,0)*dt/resistance,CAP-local)
        refill=np.where(a>0,0,refill);refill*=min(1.,central/max(refill.sum(),1e-30))
        central-=refill.sum();local+=refill
        out=np.minimum(local,.65*np.pi*(.002*a)**2*np.sqrt(2*np.maximum(p,0)/DENSITY)*dt)
        local-=out;emitted+=out
    return dict(capacity_ml=CAP*1e6,central_capacity_ml=central_cap*1e6,supply_length_m=lengths.tolist(),emitted_ml=(emitted*1e6).tolist(),remaining_ml=(central+local.sum())*1e6,
       balance_error_ml=(initial+produced-central-local.sum()-emitted.sum())*1e6,
       external_pressure_Pa=ext.tolist())

def horizontal_bound(foot):
    """Conservative XY bounding radius; not exact inter-foot collision."""
    radii=[HUB]
    for d in foot.digits:
        u=d.u
        if u.closure==1:
            radii.append(np.sqrt(N)*R/np.sqrt(u.stretch));continue
        # r_sector <= 1+C; bounding separate axes is conservative.
        rmax=np.sqrt((1-u.closure)/N+u.closure*(1+C)**2)
        scale=np.sqrt(N)*R/np.sqrt(u.stretch)
        x=d.root+d.st*L*u.stretch+d.ct*u.f*scale*(C+rmax)
        y=scale*rmax/u.f
        radii.append(np.hypot(x,y))
    return max(radii)

def layout_clearances(feet):
    """Negative entries flag candidate contact; raised limbs can still pass."""
    radii=[horizontal_bound(x) for x in feet];out=[]
    for i,a in enumerate(feet):
        for j in range(i+1,len(feet)):
            b=feet[j]
            out.append((i,j,float(np.linalg.norm(np.asarray(a.origin)-b.origin)-radii[i]-radii[j])))
    return out
