from compression64 import simulate
from pinch64 import factor
from pathlib import Path
import numpy as np
import json

rows=[]
for load in (.75,1.5,2.):
    a,stats,period=simulate(load,contact=True)
    b,base,_=simulate(load,oval=True)
    rows.append([np.column_stack([a[:,1],a[:,3],a[:,7],1000*a[:,5],1000*b[:,5]])[::6].round(7).tolist(),stats[1],base[1]])
panel="""<dialog id="pinch" style="background:#10232b;color:#effafa;border:1px solid #47737e;border-radius:16px;width:min(87vw,490px);margin:auto;padding:16px;font:14px system-ui">
<form method="dialog"><button style="float:right">Close</button></form>
<small style="color:#81dccc">RADIAL VEIN 3 · SECTION STUDY</small>
<h2>Wall contact and reopening</h2>
<select id="peak" aria-label="External load"><option>0.75 kPa</option><option selected>1.50 kPa</option><option>2.00 kPa</option></select>
<button id="playPinch">Play</button> <button id="maxPinch">Peak contact</button>
<svg viewBox="0 0 400 240" style="display:block;width:100%;margin-top:10px;background:#08191f">
<ellipse id="outline" cx="200" cy="106" fill="none" stroke="#90aab4" stroke-dasharray="4 4"/>
<path id="channel" fill="#227c97" stroke="#ffb184" stroke-width="4" stroke-linejoin="round"/>
<path id="contactLine" stroke="#ff6464" stroke-width="5"/>
<path id="interval" fill="none" stroke="#ff6464" stroke-width="7"/>
<path id="pointer" stroke="white" stroke-width="2"/>
</svg>
<input type="range" min="0" max="999" value="430" id="sample" aria-label="Replay time" style="width:100%">
<div id="measure" style="line-height:1.6"></div>
<p id="average"></p>
<small>Red marks central contact and its timing. The dashed ellipse shows the section before local indentation. Contact follows an assumed threshold. The 3D atlas retains its elliptical replay.</small>
</dialog><script>
(()=>{
const seriesPinch=ROWS,T=PERIOD,el=id=>document.getElementById(id),bar=el('sample'),btn=el('playPinch');
let timer=null;
function paint(){
 const [trace,mean,control]=seriesPinch[el('peak').selectedIndex],i=+bar.value;
 const [p,r,e,q,b]=trace[i],a=6*r*Math.exp(e),h=6*r*Math.exp(-e),k=(e/.35)**3;
 const half=k>1?Math.sqrt(Math.log(k)/4):0;
 const pts=[];
 for(let n=0;n<360;n++){
  const t=n*Math.PI/180,x=Math.cos(t);
  pts.push((200+a*x).toFixed(2)+' '+(106+h*Math.sin(t)*Math.max(0,1-k*Math.exp(-4*x*x))).toFixed(2))
 }
 el('channel').setAttribute('d','M'+pts.join('L')+'Z');
 el('outline').setAttribute('rx',a);el('outline').setAttribute('ry',h);
 el('contactLine').setAttribute('d','M'+(200-a*half)+' 106h'+2*a*half);
 el('pointer').setAttribute('d','M'+(10+i*.38)+' 214v22');
 el('measure').textContent=(i*T/100).toFixed(2)+' s · '+p.toFixed(2)+' kPa · '+(k>=1?'Contact width '+(a*half/3).toFixed(2):'Center gap '+(h*(1-k)/3).toFixed(2))+' mm';
 el('average').textContent='Outlet flow in mL/s (pinched / oval) · Now '+q.toFixed(2)+' / '+b.toFixed(2)+' · Sustained mean '+mean.toFixed(2)+' / '+control.toFixed(2)
}
function update(){
 const trace=seriesPinch[el('peak').selectedIndex][0];
 el('interval').setAttribute('d',trace.map((r,i)=>r[2]>=.35?'M'+(10+i*.38)+' 225h.42':'').join(''));
 paint()
}
function pause(){clearInterval(timer);timer=null;btn.textContent='Play'}
btn.onclick=()=>{if(timer!==null)return pause();btn.textContent='Pause';timer=setInterval(()=>{bar.value=(+bar.value+1)%1000;paint()},10*T)};
el('maxPinch').onclick=()=>{pause();const w=seriesPinch[el('peak').selectedIndex][0].map(r=>r[1]*Math.exp(r[2])*Math.sqrt(Math.max(0,Math.log(Math.max(r[2],1e-8)/.35))));bar.value=w.indexOf(Math.max(...w));paint()};
el('peak').onchange=update;bar.oninput=()=>{pause();paint()};el('pinch').onclose=pause;
el('pinchBtn').onclick=()=>{el('pinch').showModal();update()}
})();
</script>"""
s=Path('Genesis-V64-Oval.html').read_text()
s=s.replace('<button id="three64">','<button id="pinchBtn">Wall contact</button><button id="three64">')
s=s.replace('</body>',panel.replace('ROWS',json.dumps(rows,separators=(',',':'))).replace('PERIOD',str(period))+'</body>')
Path('Genesis-V64-Contact.html').write_text(s)
