from pathlib import Path
import json
from compression64 import simulate

traces=[]
for pressure in [0,.75,1.5]:
    a,_,period=simulate(pressure)
    traces.append(a[::6].round(7).tolist())
s=Path('Genesis-V64-Valves.html').read_text()
panel="""<dialog id="compress64" style="background:#10232b;color:#effafa;border:1px solid #47737e;border-radius:16px;width:min(88vw,520px);margin:auto;padding:16px;font:14px system-ui">
<form method="dialog"><button style="float:right">Close</button></form>
<small style="color:#81dccc">V64 · VENOUS RETURN</small><h2>Compression and recoil</h2>
<select id="load64" aria-label="External pressure"><option>Unloaded</option><option>0.75 kPa</option><option selected>1.50 kPa</option></select>
<button id="playLoad64">Play</button>
<svg viewBox="0 0 400 255" style="display:block;width:100%;margin-top:8px;background:#09171e">
<circle cx="87" cy="84" r="61" fill="none" stroke="#69818c" stroke-dasharray="3 4"/>
<circle id="vein64" cx="87" cy="84" r="60" fill="#227c97" stroke="#efaf83" stroke-width="6"/>
<g fill="#e1f4f4" font-size="13"><text x="179" y="40" id="radius64"/><text x="179" y="66" id="pressureLoad64"/><text x="179" y="92" id="inlet64"/><text x="179" y="118" id="outlet64"/>
<text x="12" y="165">Outlet flow · mL/s</text><text x="174" y="165" fill="#efaf83">External load</text></g>
<rect id="shade64" x="85" y="175" width="152" height="70" fill="#efaf83" opacity=".14"/>
<path id="zero64" stroke="#56606a"/><polyline id="graph64" fill="none" stroke="#70ddce" stroke-width="1.3"/>
<path id="cursor64" stroke="#fff"/></svg>
<input id="timeLoad64" aria-label="Time" type="range" min="0" max="999" value="430" style="width:100%">
<p id="timeText64"></p><small>Representative vessel section. Dashed circle shows resting radius. This separate simulation uses assumed pressure loads and does not deform the 3D atlas.</small></dialog>
<script>
(()=>{
const series=DATA64,period=PERIOD64,get=k=>document.getElementById(k+'64'),bar=get('timeLoad'),dlg=get('compress'),play=get('playLoad');
let timer=null;
const peak=Math.max(...series.flat().map(r=>Math.abs(r[5])));
function render(){
 const i=+bar.value,[beat,ext,p,r,a,b]=series[get('load').selectedIndex][i];
 get('vein').setAttribute('r',r*4);
 get('radius').textContent='Radius   '+r.toFixed(2)+' mm';
 get('pressureLoad').textContent='Inside   '+p.toFixed(2)+' kPa';
 get('inlet').textContent='In   '+(1000*a).toFixed(1)+' mL/s';
 get('outlet').textContent='Out   '+(1000*b).toFixed(1)+' mL/s';
 get('timeText').textContent=((beat-22)*period).toFixed(2)+' s   ·   External pressure '+ext.toFixed(2)+' kPa';
 get('cursor').setAttribute('d','M'+(10+i*.38)+' 175v70')
}
function plot(){
 const k=get('load').selectedIndex;
 get('graph').setAttribute('points',series[k].map((r,i)=>(10+i*.38)+','+(210-34*r[5]/peak)).join(' '));
 get('zero').setAttribute('d','M10 210h380');
 get('shade').style.opacity=k?'.14':'0';
 render()
}
function pause(){clearInterval(timer);timer=null;play.textContent='Play'}
play.onclick=()=>{if(timer!==null)return pause();play.textContent='Pause';timer=setInterval(()=>{bar.value=(+bar.value+1)%1000;render()},period*10)};
bar.oninput=()=>{pause();render()};get('load').onchange=plot;dlg.onclose=pause;
get('openLoad').onclick=()=>{dlg.showModal();plot()}
})();
</script>"""
s=s.replace('<button id="lab64">','<button id="openLoad64">Compression</button><button id="lab64">')
panel=panel.replace('DATA64',json.dumps(traces,separators=(',',':'))).replace('PERIOD64',str(period))
assert s.count('</body>')==1
Path('Genesis-V64-Compression.html').write_text(s.replace('</body>',panel+'</body>'))
