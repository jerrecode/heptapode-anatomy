"""Generate self-contained pressure replay with a closeup of each valve."""
from pathlib import Path
import json
from venous64 import run

period,trace=run()
s=Path('Genesis-V63-Flow.html').read_text()
def sub(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
sub('layout(location=0)in vec3 p;', '''uniform vec3 opening64;
vec3 flex64(vec3 p,int j,vec3 center,vec3 axis,float radius,float opening){
 float v=float((j%35)/7)*.25;
 float u=float(j%7-3)/3.;
 float k=pow(max(0.,1.-u*u),.8)*v*sin(1.570796327*min(1.,v+.25));
 vec3 d=p-center;
 return p+normalize(d-dot(d,axis)*axis)*(opening-.30)*radius*k;
}
layout(location=0)in vec3 p;''')
sub('vec3 q=mix(lo,hi,p),e=c.xyz;', 'vec3 q=mix(lo,hi,p),e=c.xyz;'+Path('outputs/v63/flex64.txt').read_text())
sub('<button id="bloodView63">','''<button id="lab64">Valve pulse</button><button id="bloodView63">''')
sub('</body>', '''<div id="valve64" hidden style="position:fixed;z-index:100;bottom:12px;left:50%;transform:translateX(-50%);width:min(90vw,410px);background:#10232bf5;color:white;padding:12px;border:1px solid #47737e;border-radius:12px;font:14px system-ui">
<button id="exit64" style="float:right">Exit</button>
<select id="choose64" aria-label="Venous valve"><option>Gonadal vein</option><option>Radial · upstream</option><option>Radial · downstream</option></select>
<button id="pause64">Pause</button>
<p id="values64"></p>
<input style="width:100%" type="range" min="0" max="599" id="phaseSlider64" aria-label="Heartbeat phase">
<small>Model estimate · negative flow indicates backflow. Drag to inspect one beat.</small></div></body>''')
# The atlas script may run before the controls are parsed.
sub('let sec61=0;', 'const valveTrace64='+json.dumps(trace[:,:9].round(8).tolist(),separators=(',',':'))+';const period64='+str(period)+''';
let labActive64=false,hold64=false,chosen64=0;
function pressure64(t){
 const z=labActive64&&hold64?Number($('phaseSlider64').value):(t/period64%1)*600;
 const i=Math.floor(z),a=valveTrace64[i],b=valveTrace64[(i+1)%600],val=k=>a[k]+(z-i)*(b[k]-a[k]);
 const loc=gl.getUniformLocation(pr,'opening64');
 if(pulse61||labActive64)gl.uniform3f(loc,val(0),val(1),val(2));else gl.uniform3f(loc,.30,.30,.30);
 if(labActive64){
   if(!hold64)$('phaseSlider64').value=i;
   const k=chosen64;
   $('values64').textContent=(1000*val(k+3)).toFixed(1)+' Pa  ·  '+(1000*val(k+6)).toFixed(2)+' mL/s  ·  '+(100*val(k)).toFixed(1)+'% radius';
 }
}
function select64(){
 const first=[3165,3197,3201][chosen64];
 only=new Set([first,first+1,first+2]);hid.clear();tour=-1;own=true;
 cam.t=H.parts[first+2].slice(5,8);cam.d=(chosen64===0?.092:.133)*Math.max(1,cv.clientHeight/cv.clientWidth);cam.a=[.24,.98,.98][chosen64];cam.e=[1.14,.91,.67][chosen64];
 sync();dirty=true
}
$('lab64').onclick=()=>{
 $('valveView63').click();labActive64=true;hold64=false;
 $('valve64').hidden=false;$('pause64').textContent='Pause';
 chosen64=$('choose64').selectedIndex;select64();
 $('choose64').onchange=()=>{chosen64=$('choose64').selectedIndex;select64()};
 $('pause64').onclick=()=>{hold64=!hold64;$('pause64').textContent=hold64?'Play':'Pause';dirty=true};
 $('phaseSlider64').oninput=()=>{hold64=true;$('pause64').textContent='Play';dirty=true};
 $('exit64').onclick=()=>$('reset').click()
};
let sec61=0;''')
sub('gl.useProgram(pr);phase64(pr,sec61);','gl.useProgram(pr);pressure64(sec61);phase64(pr,sec61);')
sub('if(live||swing||pulse61)dirty=true','if(live||swing||pulse61||(labActive64&&!hold64))dirty=true')
sub("$('reset').onclick=()=>{","$('reset').onclick=()=>{labActive64=false;hold64=false;$('valve64').hidden=true;")
Path('Genesis-V64-Valves.html').write_text(s)
