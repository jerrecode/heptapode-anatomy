"""Three compliant volumes with two inertial links. L, kPa, seconds."""
import math
import json
from pathlib import Path
import numpy as np
from pump64 import beat
from storage64 import fill
from feedback64 import support
from pinch64 import factor
from reaction64 import response

class Segments:
    def __init__(self,load):
        if not 0<=load<=2:
            raise ValueError('invalid load')
        self.load=load
        self.v=[.0425,.015,.0425]
        self.slow=[0.]*3
        self.q=[0.,0.]
        self.valves=[.3,.3]
        self.e=0.
        self.trace=[]

    @property
    def volume(self):
        return sum(self.v)

    def step(self,dt,cycle,pin,pout):
        ramp=min(1.,max(0.,2*min(cycle-24,28-cycle)))
        ext=self.load*(.5-.5*math.cos(math.pi*ramp))
        e=self.e
        strain=[v/c-1 for v,c in zip(self.v,(.0425,.015*fill(e),.0425))]
        p=[1.2+ext+5*x-2*y for x,y in zip(strain,self.slow)]
        r=15.05*math.sqrt(1+strain[1])
        goal=.4*math.tanh(max(ext-p[1]-support(r,e),0.)/.18)
        self.e+=(goal-e)*(-math.expm1(-dt/(.18 if goal<e else .09)))
        for i,x in enumerate(strain):
            self.slow[i]+=(x-self.slow[i])*(-math.expm1(-dt/.35))
        # Half of each peripheral section lies outside its pressure node.
        ends=[]
        throat=.30*math.cosh(2*e)*(factor(e)-.85)/.15/(1+strain[1])**2
        for i,dp in enumerate((pin-p[0],p[2]-pout)):
            self.valves[i]+=(min(.67,max(.09,.09+3*dp))-self.valves[i])*(-math.expm1(-dt/.045))
            k=.525/(.62*math.pi*.01505**2*1000*self.valves[i]**2)**2
            R=.85/(1+strain[2*i])**2
            ends.append(2*dp/(R+math.sqrt(R*R+4*k*abs(dp))))
            # Backward Euler drag with assumed link inertance 0.06 kPa s²/L.
            self.q[i]=(self.q[i]+dt*(p[i]-p[i+1])/.06)/(1+dt*(R+throat)/.06)
        flux=[ends[0],*self.q,ends[1]]
        self.trace.append([ext,r,e,*p,*self.v,*flux])
        for i in range(3):
            self.v[i]+=dt*(flux[i]-flux[i+1])
        if not min(self.v)>0:
            raise ArithmeticError('empty segment')
        return ends

def run(load,n):
    branch=Segments(load)
    T,_,error,_=beat(n,32,branch=branch)
    a=np.asarray(branch.trace)
    v=a[:,6:9]
    residual=np.max(abs(v[0]+np.cumsum(a[:,9:12]-a[:,10:13],axis=0)*T/n-np.vstack([v[1:],branch.v])))
    assert residual<1e-10 and error<1e-8 and np.isfinite(a).all()
    stats=[1000*a[25*n:27*n,12].mean(),1000*v[:,1].min(),max(abs(a[:,3]-a[:,5]))]
    print(load,n,stats,error,residual)
    return a[22*n:],np.array(stats)

if __name__=='__main__':
    cases=[]
    for load in (.75,1.5,2.):
        a,s=run(load,600)
        _,f=run(load,1200)
        assert max(abs(s/f-1))<.02 and a[-1,2]<.001
        rows=[]
        for x in a[::6]:
            rows.append(np.round([*x[:3],1000*x[12],0,*response(x[1],x[2]),1000*x[7],*x[3:6],1000*x[10],1000*x[11]],7).tolist())
        cases.append([rows,s[0],0])
    Path('segments64.json').write_text(json.dumps(cases))
