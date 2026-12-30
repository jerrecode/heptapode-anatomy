const fs=require('fs'),vm=require('vm'),assert=require('assert');
const s=fs.readFileSync('Genesis-V64-Stress.html','utf8');
const nodes={},$=id=>nodes[id]??={setAttribute(k,v){this[k]=v},selectedIndex:2,value:430,click(){this.onclick()}};
const ctx={window:{},$,cam:{},cv:{clientHeight:860,clientWidth:412},sync(){},clearInterval,setInterval};
vm.runInNewContext(s.slice(s.indexOf('const series='),s.indexOf('let timer=null;')), {...ctx,document:{getElementById:$}});
vm.runInNewContext(s.slice(s.indexOf('let radialTimer='),s.indexOf('window.radialDelta64=0;')+23)+'};',ctx);
$('three64').click();
for(let j=0;j<3;j++){
 $('forceLoad').selectedIndex=j;
 for(let i=0;i<1000;i++){
 $('stepLoad').value=i;$('stepLoad').oninput();
 assert.equal(ctx.window.radialDelta64,ctx.window.radialSeries64[j][i][3]/15.05-1)
 assert(!/NaN|Infinity/.test($("stressInfo").textContent));assert($("stressCurve").d.startsWith("M"));assert($("stressMarker").d.startsWith("M"));
 assert(Number.isFinite(ctx.window.outer64)&&Number.isFinite(ctx.window.middle64));assert(Math.abs(ctx.window.outer64)<=Math.abs(ctx.window.middle64)+1e-10);
 }}
$('endLoad').click();assert.equal(ctx.window.radialDelta64,0);
console.log('3000 frames and reset passed')
