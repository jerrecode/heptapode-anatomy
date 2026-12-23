import numpy as np

def frame(j):
    a=j*2*np.pi/7
    er=np.array([np.cos(a),np.sin(a),0.]);et=np.array([-np.sin(a),np.cos(a),0.])
    t=np.linspace(0,1,25)
    p=(.32+2.35*t[:,None])*er+np.stack([t*0,t*0,2.78*(1-t)**.85+.17*t],axis=1)
    # centerline tangent: centered secants avoid derivative singularity at tip
    tangent=np.gradient(p,axis=0);tangent/=np.linalg.norm(tangent,axis=1)[:,None]
    normal=np.cross(tangent,et)
    return p,et,normal,.24-.12*t

