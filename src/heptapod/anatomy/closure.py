import numpy as np
from heptapod.anatomy.bundle import closed_radius,support,RI
# Exact equal-area sector mapping, separated by radial translations during opening.
# q is normalized radial area coordinate; v is angular coordinate within a sector.
def forward(q,v,t,j,closure=1,stretch=1):
    if not 0<=closure<=1 or not .7<=stretch<=1.4: raise ValueError('control')
    q,v,t=np.broadcast_arrays(q,v,t)
    a=2*np.pi*j/7; b=a+(v-.5)*2*np.pi/7
    r=closed_radius(t,stretch)*np.sqrt(q)
    offset=(1-closure)*(.25+.78*t*stretch)
    return np.stack((r*np.cos(b)+offset*np.cos(a),r*np.sin(b)+offset*np.sin(a),.78*t*stretch),axis=-1)
# Conservative pressure transmission sensitivity, not a measured tissue law.
def isolation(load,transmission=.01,activation=0):
    if not 0<=transmission<=1 or not 0<=activation<=1: raise ValueError('control')
    s=support(load); p=(s['core_N']+transmission*s['ring_N'])/(np.pi*RI**2)
    return dict(**s,indirect_pressure_Pa=p,reservoir_gauge_Pa=2800+30000*activation+p)
