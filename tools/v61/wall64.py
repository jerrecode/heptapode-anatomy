"""Conserve swept volume for both tissue bands in the rendered radial segment."""
import radial64 as r
import numpy as np
from pathlib import Path
import json

# Only triangles that actually move contribute to swept volume.
def coefficients(part):
    t=r.tri[r.ids[r.ix[r.tri[:,0]]]==part]
    t=t[np.any(r.delta[t]!=0,axis=(1,2))]
    if part==3025: t=t[:,::-1]  # intermediate sheet faces inward
    x=r.xyz[t]-r.center
    d=r.delta[t]
    def volume(k):
        a,b,c=(x+k*d).transpose(1,0,2)
        return np.einsum('ij,ij->',a,np.cross(b,c))*1e6/6
    # Radial displacements lie in a plane, so the cubic term vanishes.
    A=(volume(1)+volume(-1))/2-volume(0)
    B=(volume(1)-volume(-1))/2
    assert min(B+2*A*r.low,B+2*A*r.high)>0
    return A,B,lambda k:volume(k)-volume(0),x,d

outer,middle,inner=[coefficients(i) for i in [2945,3025,3027]]
k=r.trace[:,:,3]/15.05-1
target=inner[0]*k*k+inner[1]*k
def solve(layer):
    a,b=layer[:2]
    u=2*target/(b+np.sqrt(b*b+4*a*target))
    assert np.isfinite(u).all() and u.min()>=r.low and u.max()<=r.high
    return u

ko,km=solve(outer),solve(middle)
print('range',ko.min(),km.min(),k.min())
print('uncorrected peak change mL',abs(outer[0]*k*k+outer[1]*k-target).max())
for layer,u in [(outer,ko),(middle,km)]:
    error=max(abs(layer[2](v)-t) for v,t in zip(u.ravel(),target.ravel()))
    print('peak swept volume error mL',error)
    assert error<1e-8

# Quantize the gains to the actual uniform precision before testing the transfer.
for layer,u in [(outer,ko),(middle,km)]:
    residual=layer[0]*u.astype('f')**2+layer[1]*u.astype('f')-target
    print('float gain error mL',abs(residual).max())
    assert abs(residual).max()<1e-4

s=r.s
def patch(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
patch('uniform float squeeze64;', 'uniform vec3 squeeze64;')
patch('(d-z*ax)*squeeze64*','(d-z*ax)*(id==2945u?squeeze64.x:id==3025u?squeeze64.y:squeeze64.z)*')
patch('gl.uniform1f(gl.getUniformLocation(pr,"squeeze64"),window.radialDelta64||0);',
      'gl.uniform3f(gl.getUniformLocation(pr,"squeeze64"),window.outer64||0,window.middle64||0,window.radialDelta64||0);')
patch('let radialTimer=null;', 'let radialTimer=null;const bands64='+json.dumps([list(layer[:2]) for layer in [outer,middle,inner]])+''';
function tissue64(k){
 const [a,b]=bands64[2],v=k*(b+a*k);
 const gain=([c,d])=>2*v/(d+Math.sqrt(d*d+4*c*v));
 window.outer64=gain(bands64[0]);window.middle64=gain(bands64[1]);
 return (bands64[0][1]*k+bands64[0][0]*k*k)-v;
}''')
patch('window.radialDelta64=r/15.05-1;','window.radialDelta64=r/15.05-1;const drift=tissue64(window.radialDelta64);')
patch('window.radialDelta64=0;', 'tissue64(0);window.radialDelta64=0;')
patch('Radial vein 3 · Local radius replay between valve seats','Radial vein 3 · Two volume-conserving tissue bands<br><span id="wallRead64"></span>')
patch("$('readLoad').textContent=", "$('wallRead64').textContent='Wall volume change avoided: '+Math.abs(drift).toFixed(3)+' mL';$('readLoad').textContent=")
Path('Genesis-V64-Wall.html').write_text(s)

# Compare nearby tissue sheets at 13 loads including both endpoints.
import verify_fusion63 as atlas
atlas.q=atlas.q.astype(float)
scale=(np.array(r.m['hi'])-r.m['lo'])/65535
rest=atlas.q[r.ix].copy()
def patch_faces(part):
    t=r.tri[r.ids[r.ix[r.tri[:,0]]]==part]
    return r.ix[t[np.linalg.norm(r.xyz[t]-r.center,axis=2).min(1)<.05]]
sheets=list(map(patch_faces,[2945,3025,3026]))
for index in np.argsort(k.ravel())[np.linspace(0,k.size-1,13).astype(int)]:
    gains=np.select([r.ids[r.ix]==2945,r.ids[r.ix]==3025],[ko.flat[index],km.flat[index]],k.flat[index])
    atlas.q[r.ix]=rest+r.delta*gains[:,None]/scale
    x,y,z=map(atlas.surface,sheets)
    assert not atlas.contacts(x,y) and not atlas.contacts(y,z) and not atlas.contacts(x,z)
atlas.q[r.ix]=rest
print('13 layer contact checks passed')
