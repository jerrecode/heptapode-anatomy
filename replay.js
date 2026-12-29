(()=>{
const runs=RUNS;
const d=document.createElement('details');
d.style.cssText='padding:10px 16px;color:#ceeee5;font:14px/1.5 system-ui';
d.innerHTML='<summary style="cursor:pointer">V60 · Physiology replay</summary><select aria-label="Experiment"></select> <output></output><input aria-label="Time" type="range" min="0" value="90" style="width:100%"><canvas width="640" height="160" style="width:100%"></canvas><div></div><small>Work in teal · chamber pressure in gold. Both curves use fixed scales of 30 kJ and 4 kPa. The anatomy and sound controls operate independently.</small>';
document.getElementById('panel').prepend(d);
const get=k=>d.querySelector(k),sel=get('select'),slider=get('input'),c=get('canvas').getContext('2d');
for(const k of Object.keys(runs))sel.add(new Option(k.replaceAll('_',' '),k));
function draw(){
 const t=runs[sel.value];slider.max=t.length-1;const r=t[+slider.value];
 get('output').textContent=r.seconds.toFixed(1)+' s';
 c.clearRect(0,0,640,160);
 for(const [key,max,col] of [['work_J',30000,'#63dec6'],['chamber_kPa',4,'#ffb969']]){
 c.beginPath();c.strokeStyle=col;c.lineWidth=3;t.forEach(v=>c.lineTo(6+628*v.seconds/18,152-142*v[key]/max));c.stroke()}
 c.fillStyle='white';c.fillRect(6+628*r.seconds/18,4,2,152);
 get('div').innerHTML=[['Work',r.work_J/1000,'kJ'],['Blood O₂',r.blood_O2_mmol/1000,'mol'],['Gut uptake',r.uptake_mmol,'mmol'],['Pressure',r.chamber_kPa,'kPa'],['Voice flow total',r.voice_mmol/1000,'mol'],['Bypass total',r.bypass_mmol/1000,'mol'],['Mean digit closure',100*r.digit_mean,'%'],['Peak transmitted ink pressure',r.ink_kPa,'kPa']].map(([n,v,u])=>n+' · '+v.toFixed(3)+' '+u).join('<br>')
}
sel.onchange=slider.oninput=draw;draw();
})();
