"""Finite local pinch, parallel slit approximation normalized to the open ellipse."""
import numpy as np

def gap(x,eta):
    # Dimensionless half gap. Contact clips negative openings.
    return np.sqrt(np.maximum(0,1-x*x))*np.maximum(0,1-(eta/.35)**3*np.exp(-4*x*x))

def table(n):
    x=(np.arange(n)+.5)/n
    h=gap(x,np.linspace(0,.4,401)[:,None])
    g=(h**3).sum(1)
    return g/g[0]

conductance=table(512)

def factor(eta):
    # The constriction occupies 15% of the viscous path. No storage there.
    return .85+.15/np.interp(1000*eta,np.arange(401),conductance)

if __name__=='__main__':
    from compression64 import simulate
    assert np.max(abs(table(1024)-conductance))<1e-6
    assert factor(0)==1 and np.all(np.diff(conductance)<=0)
    assert gap(0,.35)==0 and gap(.7,.4)>0
    for load in [1.5,2]:
        control,ref,_=simulate(load,oval=True)
        a,s,T=simulate(load,contact=True)
        b,f,_=simulate(load,1200,contact=True)
        assert s[1]<ref[1] and np.max(abs(s/f-1))<.02 and a[-1,7]<1e-5
        print('load, peak eta, duration, peak factor',load,max(a[:,7]),sum(a[:,7]>=.35)*T/600,factor(max(a[:,7])))
