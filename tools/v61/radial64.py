"""Local displacement transfer for the inter-valve segment of radial vein 3."""
import json
from pathlib import Path
import numpy as np
from fusion63 import origin,paths
from verify_fusion63 import q,ids,m,f

s=Path('Genesis-V64-Compression.html').read_text()
trace=np.asarray(json.JSONDecoder().raw_decode(s.split('const series=',1)[1])[0])
center=(origin+paths[1][4,:3])/1000
axis=paths[1][5,:3]-paths[1][3,:3]
axis/=np.linalg.norm(axis)
def vec(x):
    return 'vec3('+','.join(map(str,x.tolist()))+')'
def replace(old,new):
    global s
    assert s.count(old)==1,old
    s=s.replace(old,new)

# Verify the quadratic signed area for every possible scale in the recorded range.
parts=[2945,3025,3026,3027]
which=np.isin(ids[f[:,0]],parts)
ix,inv=np.unique(f[which],return_inverse=True)
tri=inv.reshape(-1,3)
xyz=q[ix]*((np.array(m['hi'])-m['lo'])/65535)+m['lo']
def displacement(x):
    d=x-center
    z=d@axis
    t=np.clip((abs(z)-.009)/.023,0,1)
    return (d-z[:,None]*axis)*(1-t*t*(3-2*t))[:,None]
delta=displacement(xyz)
def normals(k):
    a,b,c=(xyz+k*delta)[tri].transpose(1,0,2)
    return np.cross(b-a,c-a)
base=normals(0)
def ratio(k):
    return (normals(k)*base).sum(1)/(base*base).sum(1)
low,high=np.array([trace[:,:,3].min(),trace[:,:,3].max()])/15.05-1
a=(ratio(1)+ratio(-1))/2-1
b=(ratio(1)-ratio(-1))/2
k=np.clip(-b/(2*np.where(a>0,a,1)),low,high)
minimum=min(ratio(low).min(),ratio(high).min(),(1+b*k+a*k*k).min())
print('scale deltas',low,high,'min projected area ratio',minimum)
assert minimum>.1
for part in parts:
    assert np.any(np.linalg.norm(delta[ids[ix]==part],axis=1)>0)
valve=q[np.isin(ids,np.arange(3197,3205))]*((np.array(m['hi'])-m['lo'])/65535)+m['lo']
assert not displacement(valve).any()
replace('uniform vec3 opening64;', 'uniform float squeeze64;uniform vec3 opening64;')
replace('q=warp61(q);wp=q;', '''if(id==2945u||id==3025u||id==3026u||id==3027u){
 vec3 d=q-CENTER,ax=AXIS;float z=dot(d,ax);
 q+=(d-z*ax)*squeeze64*(1.-smoothstep(.009,.032,abs(z)));
}
q=warp61(q);wp=q;'''.replace('CENTER',vec(center)).replace('AXIS',vec(axis)))
replace('pressure64(sec61);','pressure64(sec61);gl.uniform1f(gl.getUniformLocation(pr,"squeeze64"),window.radialDelta64||0);')
replace('<button id="openLoad64">','<button id="three64">3D compression</button><button id="openLoad64">')
replace('let timer=null;', 'window.radialSeries64=series;window.radialPeriod64=period;let timer=null;')
replace('</body>', '''<div hidden id="loadPanel" style="position:fixed;bottom:10px;left:50%;transform:translateX(-50%);z-index:150;width:min(90vw,410px);background:#10232bf5;color:white;padding:12px;border-radius:12px;font:14px system-ui">
<button id="endLoad" style="float:right">Exit</button><select id="forceLoad" aria-label="Peak load"><option>Unloaded</option><option>0.75 kPa</option><option selected>1.50 kPa</option></select>
<button id="runLoad">Play</button><p id="readLoad"></p>
<input aria-label="Replay time" type="range" min="0" max="999" value="430" style="width:100%" id="stepLoad">
<small>Radial vein 3 · Local radius replay between valve seats</small></div></body>''')
replace("$('reset').onclick=()=>{",'''let radialTimer=null;
function radialPause(){clearInterval(radialTimer);radialTimer=null;$('runLoad').textContent='Play'}
function radialDraw(){
 const [beat,load,p,r,a,b]=window.radialSeries64[$('forceLoad').selectedIndex][+$('stepLoad').value];
 window.radialDelta64=r/15.05-1;dirty=true;
 $('readLoad').textContent=((beat-22)*window.radialPeriod64).toFixed(2)+' s · '+load.toFixed(2)+' kPa · '+r.toFixed(2)+' mm radius · '+(1000*b).toFixed(1)+' mL/s'
}
$('three64').onclick=()=>{
 $('reset').click();$('loadPanel').hidden=false;
 only=new Set([2945,3025,3026,3027,3197,3198,3199,3200,3201,3202,3203,3204]);own=true;tour=-1;
 cam.t=CENTER;cam.d=.27*Math.max(1,cv.clientHeight/cv.clientWidth);cam.a=.2;cam.e=.15;
 $('stepLoad').oninput=()=>{radialPause();radialDraw()};$('forceLoad').onchange=radialDraw;
 $('runLoad').onclick=()=>{if(radialTimer!==null)return radialPause();$('runLoad').textContent='Pause';
 radialTimer=setInterval(()=>{$('stepLoad').value=(+$('stepLoad').value+1)%1000;radialDraw()},window.radialPeriod64*10)};
 $('endLoad').onclick=()=>$('reset').click();sync();radialDraw()
};
$('reset').onclick=()=>{if($('loadPanel')){radialPause();$('loadPanel').hidden=true}window.radialDelta64=0;'''.replace('CENTER',json.dumps(center.tolist())))
replace('This separate simulation uses assumed pressure loads and does not deform the 3D atlas.','Select 3D compression for the same traces on radial vein 3.')
Path('Genesis-V64-Radial.html').write_text(s)
