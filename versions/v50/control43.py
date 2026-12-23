"""Small persistent actuator state; independent 7x7 terminal controls."""
import numpy as np
from foot43 import Control,Foot,layout_clearances
class State:
    def __init__(self):
        # closure, extension, flattening: normalized motor commands.
        self.state=np.zeros((7,7,3));self.state[...,1:]=.5
        self.t=0.
    def step(self,dt,command):
        command=np.asarray(command,float)
        if command.shape!=(7,7,3) or not np.isfinite(command).all() or np.any((command<0)|(command>1)) or not 0<dt<=1:raise ValueError('command')
        # Exact solution of first-order activation kinetics, no Euler instability.
        self.state+=(command-self.state)*(-np.expm1(-dt/np.array([.18,.12,.08])))
        self.t+=dt
    def controls(self,j,seal=False):
        if not 0<=j<7:raise ValueError('foot')
        a=self.state[j];stretch=.7+.6*a[:,1];flatten=.75+.55*a[:,2]
        if seal:
            # Coordinated sealing is a distinct command; individual extension
            # is synchronized, preventing gaps from mismatched lengths.
            return [Control(1,float(stretch.mean()),1.)]*7
        return [Control(float(c),float(s),float(f)) for c,s,f in zip(a[:,0],stretch,flatten)]
    def feet(self,origins=None,lifts=None,loads=None,terrain=None,strict_layout=False):
        phi=np.arange(7)*2*np.pi/7
        origins=2.67*np.column_stack((np.cos(phi),np.sin(phi))) if origins is None else np.asarray(origins,float)
        lifts=np.zeros(7) if lifts is None else np.asarray(lifts,float)
        loads=np.zeros(7) if loads is None else np.asarray(loads,float)
        if origins.shape!=(7,2) or lifts.shape!=(7,) or loads.shape!=(7,):raise ValueError('shape')
        feet=[Foot(self.controls(j),origin=origins[j],lift=lifts[j],load=loads[j],**({} if terrain is None else {'terrain':terrain})) for j in range(7)]
        if strict_layout and any(gap<0 for _,_,gap in layout_clearances(feet)):raise ValueError("candidate inter-foot overlap: adjust placement or extension")
        return feet
