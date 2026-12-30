"""Elliptical local section replay with signed orifice and viscous losses."""
from pathlib import Path
import json
import numpy as np
from compression64 import simulate
from stress64 import build

frames=[]
for load in (0,.75,1.5):
    trace,stats,_=simulate(load,oval=True)
    frames.append(trace[::6])
    eta=trace[:,7]
    assert eta.min()>=0 and eta.max()<.4 and eta[-1]<1e-6
    if load==0: assert not eta.any()
control,ref,_=simulate(1.5)
fine,high,_=simulate(1.5,1200,oval=True)
assert np.max(abs(stats/high-1))<.01 and stats[1]<ref[1]
print('peak aspect',np.exp(2*eta.max()),'peak resistance factor',np.cosh(2*eta.max()))
s=Path('Genesis-V64-Wall.html').read_text()
i=s.index('const series=')+len('const series=')
_,n=json.JSONDecoder().raw_decode(s[i:])
s=build(s[:i]+json.dumps(np.array(frames).round(8).tolist(),separators=(',',':'))+s[i+n:])
def sub(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
sub('uniform vec3 squeeze64;', 'uniform float oval64;uniform vec3 squeeze64;')
sub(' q+=(d-z*ax)*',''' float w=1.-smoothstep(.009,.032,abs(z));
 vec3 u=normalize(cross(ax,vec3(0.,1.,0.))),v=cross(ax,u);
 float stretch=exp(oval64*w);
 q+=(d-z*ax)*''')
sub('squeeze64.z)*(1.-smoothstep(.009,.032,abs(z)));','''squeeze64.z)*w;
 vec3 rel=d*(1.+(id==2945u?squeeze64.x:id==3025u?squeeze64.y:squeeze64.z)*w);
 q+=u*dot(rel,u)*(stretch-1.)+v*dot(rel,v)*(1./stretch-1.);''')
sub('pressure64(sec61);','pressure64(sec61);gl.uniform1f(gl.getUniformLocation(pr,"oval64"),window.eta64||0);')
sub('[beat,load,p,r,a,b]', '[beat,load,p,r,a,b,volume,eta]')
sub('window.radialDelta64=r/','window.eta64=eta;window.radialDelta64=r/')
sub('tissue64(0);','window.eta64=0;tissue64(0);')
sub("'Wall volume change avoided: '+Math.abs(drift).toFixed(3)+' mL'", "'Axis ratio '+Math.exp(2*eta).toFixed(2)+' · Viscous resistance ×'+Math.cosh(2*eta).toFixed(2)")
sub('Two volume-conserving tissue bands','Elliptical section · area preserved at equal radius')
sub('Circular section · closed ends','Circular stress reference only · closed ends')
sub('mm radius ·','mm equivalent radius ·')
sub("get('vein').setAttribute('r',r*4);","""const stretch=Math.exp(series[get('load').selectedIndex][i][7]);
 get('vein').setAttribute('r',r*4);
 get('vein').setAttribute('transform','translate(87 84) scale('+stretch+' '+1/stretch+') translate(-87 -84)');""")
Path('Genesis-V64-Oval.html').write_text(s)
