"""Experimental venous return path. L, kPa and seconds."""
from pump64 import beat
import numpy as np
import math

class Branch:
    def __init__(self,load):
        if not 0<=load<=2:
            raise ValueError('external pressure outside test range')
        self.load=load
        self.volume=.10
        self.slow=0.
        self.opening=np.full(2,.3)
        self.trace=[]
        self.contact=False
        self.reaction=None
        self.storage=None
        self.oval=False
        self.eta=0.

    def step(self,dt,cycle,pin,pout):
        # Four-cycle load, smooth onset and release over half a beat.
        ramp=min(1.,max(0.,2*min(cycle-24,28-cycle)))
        external=self.load*(.5-.5*math.cos(math.pi*ramp))
        fill=1. if self.storage is None else self.storage(self.eta)
        capacity=.085+.015*fill if self.storage else .1
        strain=self.volume/capacity-1
        radius=math.sqrt(1+strain)
        p=1.2+external+3*strain+2*(strain-self.slow)
        self.slow+=(strain-self.slow)*(-math.expm1(-dt/.35))
        dp=np.array([pin-p,p-pout])
        self.opening+=(np.clip(.09+dp*3,.09,.67)-self.opening)*(-math.expm1(-dt/.045))
        # Series losses dp=R*Q+K*Q*abs(Q), signed leakage through the residual aperture.
        # a=r exp(eta), b=r exp(-eta). Hypothetical reversible flattening.
        if self.oval:
            support=0. if self.reaction is None else self.reaction(15.05*radius,self.eta)
            goal=.40*math.tanh(max(external-p-support,0.)/.18)
            tau=.18 if self.storage and goal<self.eta else .09
            self.eta+=(goal-self.eta)*(-math.expm1(-dt/tau))
        if self.storage:
            radius=math.sqrt(self.volume/(.085+.015*self.storage(self.eta)))
        resistance=2*math.cosh(2*self.eta)/radius**4
        if self.contact:
            from pinch64 import factor
            resistance*=factor(self.eta)
        loss=1/(.62*math.pi*.01505**2*1000*self.opening**2)**2*1050/2000
        q=2*dp/(resistance+np.sqrt(resistance**2+4*loss*abs(dp)))
        self.trace.append([cycle,external,p,15.05*radius,*q,self.volume]+([self.eta] if self.oval else []))
        self.volume+=dt*(q[0]-q[1])
        if not self.volume>0:
            raise ArithmeticError('collapse')
        return q

def simulate(load,n=600,oval=False,contact=False,reaction=None,storage=None):
    b=Branch(load)
    b.reaction=reaction
    b.storage=storage
    b.oval=oval or contact
    b.contact=contact
    period,x,error,drift=beat(n,32,branch=b)
    a=np.asarray(b.trace)
    dt=period/n
    residual=np.max(abs(.1+dt*np.cumsum(a[:,4]-a[:,5])-np.r_[a[1:,6],b.volume]))
    assert residual<1e-10 and error<1e-8
    stats=np.array([a[25*n:27*n,3].mean(),a[25*n:27*n,5].mean()*1000,x[:,18].mean()*period])
    print(load,n,stats,'system L',error,'branch L',residual)
    return a[22*n:],stats,period

if __name__=='__main__':
    a,base,_=simulate(0)
    b,loaded,_=simulate(1.5)
    _,fine,_=simulate(1.5,1200)
    assert np.max(abs(loaded/fine-1))<.01
    assert np.all(loaded[:2]<base[:2])
    assert abs(b[-1,3]-a[-1,3])<.1
    try: Branch(-1)
    except ValueError: pass
    else: raise AssertionError
