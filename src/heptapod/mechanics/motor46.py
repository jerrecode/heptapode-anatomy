"""Reduced tendon-actuated muscular-hydrostat dynamics, SI.
Three generalized coordinates per terminal digit: closure, ln(stretch),
ln(flattening command). A six-channel tension-only actuator model is a
candidate phenomenological law, NOT an identified physiological constitutive law.
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import json
from heptapod.anatomy.foot43 import Control
SHAPE=(7,7,3)
LO=np.array([0.,np.log(.7),np.log(.75)])
HI=np.array([1.,np.log(1.4),np.log(1.3)])
FMAX=np.array([[1500.,1500.],[1900.,2100.],[1100.,1100.]])
# Series passive spring lengths, effective tendon stiffness and muscle stiffness.
KT=np.array([[240e3,240e3],[270e3,300e3],[200e3,200e3]])
KM=np.array([[12e3,12e3],[16e3,16e3],[8e3,8e3]])
KE=KT*KM/(KT+KM)
# slack lengths intentionally allow free motion until length limits are approached
SLACK=np.array([[.400,.445],[.41,.84],[.23,.23]])
REST_TENDON=np.array([[.12,.12],[.095,.20],[.055,.055]])
STRUCT=np.array([38.,180.,65.])
DAMP=np.array([25.,150.,50.])
TAU=.09;SENSOR_TAU=.045
CONTACT_LEVER=.105;CONTACT_K=22000.
# 8 axial tactile domains; selected distal-heavy load profile
t=(np.arange(8)+.5)/8
WEIGHT=(.3+t*t);WEIGHT/=WEIGHT.sum()
# nominal receptor patch area (not anatomical cell count)
PATCH_AREA=.006*(1-.65*t)**2
def _finite(x,shape,name):
    x=np.asarray(x,float)
    if x.shape!=shape or not np.isfinite(x).all():raise ValueError(name)
    return x
def lengths(q):
    c,l,f=np.moveaxis(np.asarray(q),-1,0)
    # Positive channel shortens with increasing q; negative channel lengthens.
    L=np.stack((np.stack((.40-.08*c,.40+.08*c),-1),
          np.stack((.38*np.exp(-l/2),.78*np.exp(l)),-1),
          np.stack((.21*np.exp(-f),.21*np.exp(f)),-1)),-2)
    D=np.stack((np.stack((np.full_like(c,-.08),np.full_like(c,.08)),-1),
          np.stack((-.5*L[...,1,0],L[...,1,1]),-1),
          np.stack((-L[...,2,0],L[...,2,1]),-1)),-2)
    return L,D
def evaluate(q,a,capacity,stop):
    """Generalized force by virtual work, elastic energy, contact force."""
    L,J=lengths(q);active=a*FMAX*capacity[...,None,None]
    elong=np.maximum(L-SLACK,0);elastic=KE*elong;force=active+elastic
    pen=CONTACT_LEVER*np.maximum(q[...,0]-stop,0)
    contact=CONTACT_K*pen
    Q=-(force*J).sum(axis=-1)-STRUCT*q
    Q[...,0]-=CONTACT_LEVER*contact
    # Active plateau force is fixed for the duration of a mechanical step.
    potential=(.5*KE*elong**2+active*L).sum(axis=(-1,-2))+.5*(STRUCT*q*q).sum(axis=-1)+.5*CONTACT_K*pen**2
    return dict(Q=Q,force=force,active=active,passive=elastic,L=L,J=J,
                tendon_extension=force/KT,muscle_length=L-REST_TENDON-force/KT,contact=contact,
                potential=potential)
def implicit_bisection(q,a,capacity,stop,dt,iterations=32):
    """Projected backward Euler on convex coordinate-separable potentials."""
    lo=np.broadcast_to(LO,q.shape).copy();hi=np.broadcast_to(HI,q.shape).copy()
    # Monotone residual; bisection also identifies a constrained endpoint.
    for i in range(iterations):
        mid=(lo+hi)*.5
        R=DAMP*(mid-q)/dt-evaluate(mid,a,capacity,stop)['Q']
        lo=np.where(R<0,mid,lo);hi=np.where(R<0,hi,mid)
    out=(lo+hi)*.5
    # represent hard-end contacts exactly; avoid tiny artificial opening gaps
    out=np.where(out-LO<1e-7,LO,out);out=np.where(HI-out<1e-7,HI,out)
    return out
def implicit_step(q,a,capacity,stop,dt):
    # Newton acceleration with projected KKT residual check; fallback is the
    # monotone bisection oracle. Positive diagonal Hessian from convex lengths.
    active=a*FMAX*capacity[...,None,None]
    x=q.copy()
    for _ in range(7):
        L,J=lengths(x);F=active+KE*np.maximum(L-SLACK,0)
        second=L.copy();second[...,0,:]=0;second[...,1,0]*=.25
        grad=(F*J).sum(axis=-1)+STRUCT*x
        grad[...,0]+=CONTACT_K*CONTACT_LEVER**2*np.maximum(x[...,0]-stop,0)
        hess=(KE*(L>SLACK)*J**2+F*second).sum(axis=-1)+STRUCT
        hess[...,0]+=CONTACT_K*CONTACT_LEVER**2*(x[...,0]>stop)
        residual=DAMP*(x-q)/dt+grad
        x=np.clip(x-residual/(DAMP/dt+hess),LO,HI)
    residual=DAMP*(x-q)/dt-evaluate(x,a,capacity,stop)['Q']
    proj=x-np.clip(x-residual/(DAMP/dt),LO,HI)
    if np.max(abs(proj))>1e-8:return implicit_bisection(q,a,capacity,stop,dt)
    return x

def sealing_command(command,state,feet):
    """Coordination gate: target closure 1 only once longitudinal lengths align.
    No snapping of simulated states. Exactly coincident surfaces not guaranteed.
    """
    cmd=_finite(command,SHAPE,'command').copy()
    flags=np.asarray(feet,bool)
    if flags.shape!=(7,):raise ValueError('seal flags')
    for j in np.flatnonzero(flags):
        cmd[j,:,1]=cmd[j,:,1].mean();cmd[j,:,2]=0
        # Movement still governed by the physical actuator model.
        cmd[j,:,0]=1. if np.ptp(state.q[j,:,1])<.001 else .97
    return cmd

@dataclass
class State:
    q:np.ndarray
    act:np.ndarray
    integral:np.ndarray
    sensed:np.ndarray
    velocity:np.ndarray
    force_mode:np.ndarray
    seal_latched:np.ndarray
    t:float=0.
    mechanical_work_J:float=0.
    dissipated_lower_bound_J:float=0.
    def __post_init__(self):
        self.q=_finite(self.q,SHAPE,'q').copy()
        self.act=_finite(self.act,SHAPE+(2,),'act').copy()
        self.integral=_finite(self.integral,SHAPE,'integral').copy()
        self.sensed=_finite(self.sensed,(7,7),'sensed').copy()
        self.velocity=_finite(self.velocity,SHAPE,'velocity').copy()
        self.force_mode=np.asarray(self.force_mode,bool).copy();self.seal_latched=np.asarray(self.seal_latched,bool).copy()
        if self.seal_latched.shape!=(7,) or self.force_mode.shape!=(7,7) or np.any(self.q<LO-1e-8) or np.any(self.q>HI+1e-8) or np.any((self.act<0)|(self.act>1)) or np.any(self.sensed<0):raise ValueError('state bounds')
        if not np.isfinite([self.t,self.mechanical_work_J,self.dissipated_lower_bound_J]).all() or self.t<0 or self.dissipated_lower_bound_J<0:raise ValueError('ledger')
    @classmethod
    def new(cls):return cls(np.zeros(SHAPE),np.zeros(SHAPE+(2,)),np.zeros(SHAPE),np.zeros((7,7)),np.zeros(SHAPE),np.zeros((7,7),bool),np.zeros(7,bool))
    def advance(self,command,stop,grip_force,dt=.01,capacity=None,coactivation=.06,seal=None):
        command=_finite(command,SHAPE,'command');stop=_finite(stop,(7,7),'stop')
        gf=_finite(grip_force,(7,7),'grip force');capacity=np.ones((7,7)) if capacity is None else _finite(capacity,(7,7),'capacity')
        if np.any(command<LO-1e-9) or np.any(command>HI+1e-9) or np.any((stop<0)|(stop>1.5)) or np.any((gf<0)|(gf>2500)) or np.any((capacity<0)|(capacity>1)) or not np.isfinite([dt,coactivation]).all() or not 1e-5<=dt<=.05 or not 0<=coactivation<=.35:raise ValueError('input bounds')
        flags=np.zeros(7,bool) if seal is None else np.asarray(seal,bool)
        if flags.shape!=(7,):raise ValueError('seal')
        # Reflex cannot engage on a contact target, or before length alignment.
        ready=flags & np.all(stop>1,axis=1) & np.all(gf==0,axis=1) & np.all(command[...,0]==1,axis=1) & (np.ptp(self.q[...,1],axis=1)<.001)
        old=self.q.copy();m=evaluate(old,self.act,capacity,stop)
        self.sensed+=(m['contact']-self.sensed)*(-np.expm1(-dt/SENSOR_TAU))
        # Local switch between position tracking and force regulation.
        want=gf>0
        mode=want & ((self.sensed>7)|(self.force_mode & (self.sensed>2))) & (command[...,0]>old[...,0]-.035)
        switch=mode!=self.force_mode
        self.integral[...,0]=np.where(switch,0,self.integral[...,0])
        self.force_mode=mode
        error=command-old;error[...,0]=np.where(mode,(gf-self.sensed)/350,error[...,0])
        # Prevent further closure when the commanded position ceiling is reached.
        error[...,0]=np.where((old[...,0]>=command[...,0])&(error[...,0]>0),0,error[...,0])
        kp=np.array([3.2,5.0,4.0]);ki=np.array([2.5,4.,3.]);kd=np.array([.14,.2,.11])
        raw=kp*error+self.integral-kd*self.velocity
        allowed=(abs(raw)<.93)|(np.sign(error)!=np.sign(raw))
        self.integral=np.clip(self.integral+dt*ki*error*allowed,-.85,.85)
        raw=np.clip(kp*error+self.integral-kd*self.velocity,-1,1)
        # Reflex unloading if strong contact exceeds desired force.
        overload=want & (self.sensed>gf+120)
        raw[...,0]=np.where(overload,np.minimum(raw[...,0],-.15),raw[...,0])
        raw[...,0]=np.where(ready[:,None]&(old[...,0]>.98),np.maximum(raw[...,0],.72),raw[...,0])
        ask=np.stack((np.clip(coactivation+np.maximum(raw,0),0,1),np.clip(coactivation+np.maximum(-raw,0),0,1)),-1)
        self.act+=(ask-self.act)*(-np.expm1(-dt/TAU))
        new=implicit_step(old,self.act,capacity,stop,dt)
        # Coordinated self-contact constraint only after all seven digits
        # have reached closure end stops. Equal-damping projection imposes
        # common extension (ideal seal coupling, not adhesion mechanics).
        self.seal_latched=ready & np.all(new[...,0]==1,axis=1) & (np.ptp(new[...,1],axis=1)<.001)
        for j in np.flatnonzero(self.seal_latched):new[j,:,1]=new[j,:,1].mean()
        self.velocity=(new-old)/dt;self.q=new
        oldM=evaluate(old,self.act,capacity,stop);newM=evaluate(new,self.act,capacity,stop)
        self.mechanical_work_J+=float(np.sum(oldM['active']*(oldM['L']-newM['L'])))
        self.dissipated_lower_bound_J+=float(np.sum(DAMP*(new-old)**2/dt))
        self.t+=dt
        return newM
    def observe(self,stop,capacity=None):
        capacity=np.ones((7,7)) if capacity is None else capacity
        m=evaluate(self.q,self.act,capacity,stop)
        normal=m['contact'][...,None]*WEIGHT
        pressure=normal/PATCH_AREA
        # Afferent variables: regional pressure, muscle length and tendon load.
        # Pressure is phenomenological, not actual resolved surface contact.
        return dict(contact_N=m['contact'],pressure_Pa=pressure,force_N=m['force'],
                    tendon_extension_m=m['tendon_extension'],muscle_length_m=m['muscle_length'],
                    proprioception=np.stack((self.q,self.velocity),-1),
                    mean_activation=np.mean(self.act,axis=(-1,-2)),
                    # Only contact pressure passed as external; V45 already
                    # applies an activation dependent tissue contribution.
                    external_Pa=np.minimum(12000.,np.mean(pressure,axis=-1)))
    def controls(self):
        return [[Control(float(q[0]),float(np.exp(q[1])),float(np.exp(q[2]))) for q in row] for row in self.q]
    def save(self,path):
        data={k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in vars(self).items()}
        Path(path).write_text(json.dumps({'schema':'heptapod-motor-v46',**data},separators=(',',':')))
    @classmethod
    def restore(cls,path):
        d=json.loads(Path(path).read_text())
        if d.pop('schema',None)!='heptapod-motor-v46':raise ValueError('schema')
        return cls(**d)
