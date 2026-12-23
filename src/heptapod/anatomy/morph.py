import numpy as np
A=np.pi/7
# Unit closed bundle radius; sector interior reference point.
C=.5

def profile(closure,n=4097):
    if not 0<=closure<=1: raise ValueError('closure')
    th=np.linspace(0,2*np.pi,n); x=np.cos(th); y=np.sin(th)
    circle=-C*x+np.sqrt(1-C*C*y*y)
    den=np.abs(y)*np.cos(A)-x*np.sin(A)
    side=np.divide(C*np.sin(A),den,out=np.full_like(den,np.inf),where=den>0)
    sector=np.minimum(circle,side)
    r2=(1-closure)/7+closure*sector**2
    area=np.trapezoid(r2,th)/2
    r2*= (np.pi/7)/area
    r=np.sqrt(r2)
    # Translate outward to keep each domain inside its own angular territory.
    offset=max(0,float(np.max(r*(np.abs(y)/np.tan(A)-x)-C)))
    offset+=.65*(1-closure)
    if closure==1: offset=0
    cdf=np.r_[0,np.cumsum((r2[1:]+r2[:-1])/2*np.diff(th))];cdf/=cdf[-1]
    return th,r,cdf,offset

def boundary(c,t=.25,stretch=1):
    th,r,_,off=profile(c); R=np.sqrt(7)*.105*(1-.65*t)/np.sqrt(stretch)
    return R*np.column_stack((C+off+r*np.cos(th),r*np.sin(th)))

def map_points(q,v,t,c,stretch=1):
    th,r,cdf,off=profile(c); ang=np.interp(v,cdf,th); rr=np.interp(ang,th,r)*np.sqrt(q); R=np.sqrt(7)*.105*(1-.65*t)/np.sqrt(stretch)
    return np.stack((R*(C+off+rr*np.cos(ang)),R*rr*np.sin(ang),.78*t*stretch),axis=-1)
