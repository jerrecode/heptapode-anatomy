"""Deforming vascular connector and pressure-dependent circulation model (SI).
Candidate routing centerlines; not a certified collision-free volumetric implant.
Foot-local frames move together with the foot. The primary limb itself is fixed.
"""
from functools import lru_cache
import numpy as np
from heptapod.anatomy.digit44 import Digit,AR,VE,ART_R,VEI_R
from heptapod.anatomy.foot43 import Control, L, R, flat
from heptapod.anatomy.limb_frame44 import frame
from heptapod.physiology.perfusion44 import MU,SHUNT_R,segment_volumes

TA=2*np.pi
SPEC=((AR,ART_R,.108,.216,.0075,.0048),(VE,VEI_R,.151,.239,.0085,.0052))
def length(p):return np.linalg.norm(np.diff(p,axis=0),axis=-1).sum()
def res(l,r):return 8*MU*l/(np.pi*r**4)
def polar(r,a,z):return np.array([r*np.cos(a),r*np.sin(a),z])
def bezier(a,b,c,d,n=25):
    t=np.linspace(0,1,n)[:,None];return (1-t)**3*a+3*(1-t)**2*t*b+3*(1-t)*t*t*c+t**3*d
def ref_port(d,kind,t=0):
    xy,frac,*_=SPEC[kind];return d.forward(np.r_[t*L,np.array(xy)*R*(1-.65*t)])
def leg_end(j,kind):
    p,et,n,r=frame(j);path=p+r[:,None]*((.31 if kind==0 else -.31)*et+.53*n)
    # Exact legacy lumen uses segment proximal radius; see V44 data.
    return path[-1]-np.r_[p[-1,:2],0.],float(np.sum(res(np.linalg.norm(np.diff(path,axis=0),axis=-1),.045*r[:-1])))

def routes(j,controls,lift=0.,origin=(0.,0.)):
    if len(controls)!=7 or not 0<=j<7 or not np.isfinite(lift):raise ValueError('state')
    root=np.r_[np.asarray(origin,float),lift];ds=[Digit(k,u,flat,0) for k,u in enumerate(controls)]
    result=[]
    for kind,(_,_,rr,z,rad,brad) in enumerate(SPEC):
        a=np.arange(7)*TA/7
        ring=[np.array([polar(rr,t,z) for t in np.linspace(a[k],a[k]+TA/7,17)])+root for k in range(7)]
        e,rl=leg_end(j,kind);node=polar(rr,a[j],z)
        # Connector start is the V44 limb lumen in the fixed primary-limb frame.
        # For a lifted foot the fixed anchor and moving ring are distinct.
        start=e+np.r_[origin,0];end=node+root
        feed=bezier(start,start+np.array([0,0,.03]),end+np.array([0,0,.025]),end)
        branches=[];axial=[]
        for k,d in enumerate(ds):
            e=ref_port(d,kind);nextp=ref_port(d,kind,.025)
            tangent=nextp-e;tangent/=np.linalg.norm(tangent)
            start=polar(rr,a[k],z)
            # offset control point keeps the path near its own sector, endpoint
            # tangent matches the direction of incoming material vessel.
            offset=.055 if kind==0 else .070
            p1=start+polar(offset,a[k],0)
            # Approach low, spread roots late: keep the downward bend
            # beyond the load-bearing cartilage ring when possible.
            handle=min(.055,.25*np.linalg.norm(e-start))
            # continuous reduction (no abrupt change during closure).
            blend=np.clip((.083-e[2])/.025,0,1)*np.clip((np.linalg.norm(e[:2])-.265)/.03,0,1)
            handle=(1-blend)*handle+blend*min(handle,.008)
            p2=e-tangent*handle
            branches.append(bezier(start,p1,p2,e)+root)
            ts=np.linspace(0,1,65);xy=np.array(SPEC[kind][0])
            axial.append(d.forward(np.column_stack((ts*L,(R*(1-.65*ts))[:,None]*xy)))+root)
        result.append(dict(ring=ring,feed=feed,branches=branches,axial=axial,ring_r=rad,branch_r=brad,leg_R=rl))
    return result

@lru_cache(maxsize=256)
def digit_shape(control):
    """Equivalent elliptical sections measured on the mapped vessel boundaries."""
    d=Digit(0,control)
    t=np.linspace(0,1,9);mid=(t[1:]+t[:-1])/2
    angles=np.arange(24)*TA/24;out=[]
    for xy,r,*_ in SPEC:
        center=lambda ts: np.column_stack((ts*L,(R*(1-.65*ts))[:,None]*np.array(xy)))
        c0=center(t);c=d.forward(c0)
        dif=np.diff(c,axis=0);le=np.linalg.norm(dif,axis=-1);u=dif/le[:,None]
        p=center(mid)[:,None,:]+np.stack([np.zeros((8,24)),(R*(1-.65*mid)*r)[:,None]*np.cos(angles),(R*(1-.65*mid)*r)[:,None]*np.sin(angles)],axis=-1)
        w=d.forward(p);w-=w.mean(axis=1,keepdims=True)
        w-=np.sum(w*u[:,None,:],axis=-1)[...,None]*u[:,None,:]
        eig=np.linalg.eigvalsh(np.einsum('nki,nkj->nij',w,w)/24)
        b,a=np.sqrt(2*np.maximum(eig[:,1:].T,1e-16))
        resistance=4*MU*le*(a*a+b*b)/(np.pi*a**3*b**3)
        out.append((resistance,a,b,le))
    return tuple(out)

def unit_ladder(control,activation):
    aa,vv=[x[0] for x in digit_shape(control)]
    vol=segment_volumes();sh=SHUNT_R/(1+2*activation)*vol.mean()/vol
    M=np.zeros((16,16));rhs=np.zeros(16)
    def edge(i,j,G,p=0):
        M[i,i]+=G
        if j is None:rhs[i]+=p*G
        else:M[j,j]+=G;M[i,j]-=G;M[j,i]-=G
    for i in range(8):
        edge(i,i-1 if i else None,1/aa[i],1)
        edge(i+8,i+7 if i else None,1/vv[i])
        edge(i,i+8,1/sh[i])
    p=np.linalg.solve(M,rhs);q=(p[:8]-p[8:])/sh
    return q,p,1/q.sum()

def collapse(p,ext,kind):
    # Provisional area-pressure curve; artery has higher passive area floor.
    floor=.55 if kind==0 else .12
    x=np.clip((p-ext)/(1800 if kind==0 else 1100),-60,60)
    # exactly one at large positive transmural pressure; finite zero-pressure area.
    return floor+(1-floor)/(1+np.exp(-x))

def solve_foot(controls,activation,head=13000.,venous=4000.,external=0.,j=0,
               blocked_ring=None,lift=0.,origin=(0.,0.),tol=1e-7,maxiter=150):
    activation=np.asarray(activation,float);external=np.broadcast_to(np.asarray(external,float),(7,))
    if activation.shape!=(7,) or any(not isinstance(c,Control) for c in controls) or len(controls)!=7 or not np.isfinite(np.r_[activation,head,venous,external]).all() or np.any((activation<0)|(activation>1)) or min(head,venous,float(external.min()))<0:raise ValueError('inputs')
    paths=routes(j,controls,lift,origin)
    unit=[unit_ladder(c,a) for c,a in zip(controls,activation)]
    digit_R=np.array([x[2] for x in unit]);branch_R=np.array([[res(length(q),v['branch_r']) for q in v['branches']] for v in paths])
    ring_R=np.array([[res(length(q),v['ring_r']) for q in v['ring']] for v in paths])
    feed_R=np.array([v['leg_R']+res(length(v['feed']),.005625) for v in paths])
    if blocked_ring is not None:
        kind,k=blocked_ring
        if kind not in (0,1) or not 0<=k<7:raise ValueError('occlusion index')
        ring_R[kind,k]=np.inf
    ext=external+3500*activation+1800*np.array([u.closure for u in controls])
    area=np.ones((2,7));boundary=np.array([venous+head,venous]);p=np.zeros((2,7))
    def linear(area):
        br=branch_R/area**2;Rtot=digit_R+br.sum(axis=0)
        A=np.zeros((14,14));rhs=np.zeros(14)
        def edge(i,k,R):
            G=1/R;A[i,i]+=G;A[k,k]+=G;A[i,k]-=G;A[k,i]-=G
        for kind in (0,1):
            o=kind*7;A[o+j,o+j]+=1/feed_R[kind];rhs[o+j]+=boundary[kind]/feed_R[kind]
            for k in range(7):edge(o+k,o+(k+1)%7,ring_R[kind,k])
        for k in range(7):edge(k,k+7,Rtot[k])
        p=np.linalg.solve(A,rhs).reshape(2,7)
        q=(p[0]-p[1])/Rtot
        rootp=np.stack((p[0]-br[0]*q,p[1]+br[1]*q))
        return p,q,rootp,A,rhs
    for iteration in range(1,maxiter+1):
        p,q,rp,A,rhs=linear(area)
        target=np.stack([collapse((p[k]+rp[k])/2,ext,k) for k in range(2)])
        error=float(abs(target-area).max())
        if error<tol:break
        area=.65*area+.35*target
    else:raise RuntimeError('pressure-area iteration did not converge')
    beds=np.array([u[0]*max(0,rp[0,k]-rp[1,k]) for k,u in enumerate(unit)])
    # ring flow orientation; venous boundary flux is outgoing.
    ring_flow=(p-np.roll(p,-1,axis=1))/ring_R
    bflux=np.array([(boundary[0]-p[0,j])/feed_R[0],(p[1,j]-boundary[1])/feed_R[1]])
    kcl=float(max(abs(A@p.ravel()-rhs).max(),abs(bflux-q.sum()).max(),abs(beds.sum(axis=1)-q).max()))
    return dict(flow=beds,ring_Pa=p,root_Pa=rp,ring_flow=ring_flow,branch_flow=q,branch_area=area,
                boundary_flux=bflux,kcl=kcl,iterations=iteration,area_residual=error,paths=paths,
                branch_R=branch_R,feed_R=feed_R,ring_R=ring_R,digit_R=digit_R)

def solve_body(controls,activation,**kw):
    if len(controls)!=7 or any(len(c)!=7 for c in controls) or np.shape(activation)!=(7,7):raise ValueError('body shape')
    ext=np.broadcast_to(np.asarray(kw.pop('external',0.),float),(7,7));feet=[solve_foot(c,a,j=j,origin=2.67*np.array([np.cos(j*TA/7),np.sin(j*TA/7)]),external=ext[j],**kw) for j,(c,a) in enumerate(zip(controls,activation))]
    return dict(feet=feet,flow=np.array([f['flow'] for f in feet]),max_kcl=max(f['kcl'] for f in feet))

def geometric_audit(paths,load=7000.,lift=0.,origin=(0.,0.),hub_fn=None):
    """Sample candidate conduit walls against inherited hub materials and other
    new arterial/venous routes. Rigid passage and exterior counts are reported,
    not erased by changing material precedence."""
    from heptapod.anatomy.foot43 import hub_material
    hub_material=hub_material if hub_fn is None else hub_fn
    def shell(p,r):
        tangent=np.gradient(p,axis=0);tangent/=np.linalg.norm(tangent,axis=1)[:,None]
        # Robust orientation for almost vertical sections.
        ref=np.eye(3)[np.argmin(abs(tangent),axis=1)]
        x=np.cross(tangent,ref);x/=np.linalg.norm(x,axis=1)[:,None];y=np.cross(tangent,x)
        a=np.arange(12)*TA/12
        return (p[:,None,:]+r*(np.cos(a)[None,:,None]*x[:,None,:]+np.sin(a)[None,:,None]*y[:,None,:])).reshape(-1,3)
    allr=[]
    for kind,v in enumerate(paths):
        for label,lines,r in [('ring',v['ring'],v['ring_r']*1.25),('branch',v['branches'],v['branch_r']*1.25),('feed',[v['feed']],.008)]:
            for k,line in enumerate(lines):allr.append((kind,label,k,line,r))
    count=0;rigid=0;ink=0;outside=0;inter=0;details=[]
    for kind,label,k,p,r in allr:
        pts=shell(p,r)
        m=hub_material(pts-[0,0,lift],load,flat,origin)
        co=np.zeros(len(pts),bool)
        for k2,l2,i2,q,r2 in allr:
            if k2==kind:continue
            u=q[1:]-q[:-1];dd=np.sum(u*u,axis=1)
            offset=pts[:,None,:]-q[None,:-1,:]
            v=np.clip(np.sum(offset*u,axis=-1)/np.maximum(dd,1e-30),0,1)
            dist=np.sum((offset-v[...,None]*u)**2,axis=-1)
            co|=np.min(dist,axis=1)<r2*r2
        a=int(np.isin(m,[8,9]).sum());b=int(np.isin(m,[10,11,12]).sum());c=int((m==0).sum());e=int(co.sum())
        count+=len(pts);rigid+=a;ink+=b;outside+=c;inter+=e
        details.append(dict(kind=['artery','vein'][kind],component=label,index=k,rigid=a,ink=b,outside=c,opposite_network=e))
    return dict(samples=count,rigid=rigid,ink=ink,outside_legacy_hub=outside,cross_network=inter,details=details)
