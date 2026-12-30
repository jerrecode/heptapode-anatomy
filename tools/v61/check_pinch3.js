const fs=require('fs'),vm=require('vm'),assert=require('assert');
const s=fs.readFileSync('Genesis-V64-Closure.html','utf8');
const nodes={},$=id=>nodes[id]??={options:[{},{},{}],setAttribute(k,v){this[k]=v},selectedIndex:2,value:430,click(){this.onclick()}};
const ctx={window:{},$,cam:{},cv:{clientHeight:860,clientWidth:412},sync(){},clearInterval,setInterval};
vm.runInNewContext(s.slice(s.indexOf('const series='),s.indexOf('let timer=null;')), {...ctx,document:{getElementById:$}});
vm.runInNewContext(s.slice(s.indexOf('let radialTimer='),s.indexOf('window.radialDelta64=0;')+23)+'};',ctx);
ctx.window.pinched64=JSON.parse(s.split('window.pinched64=')[1].split(',T=')[0]);$('pinch3').click();
for(let j=0;j<3;j++){
 $('forceLoad').selectedIndex=j;
 for(let i=0;i<1000;i++){
 $('stepLoad').value=i;$('stepLoad').oninput();
 assert.equal(ctx.window.radialDelta64,ctx.window.pinched64[j][0][i][1]/15.05-1)
 }}
$('endLoad').click();assert.equal(ctx.window.radialDelta64,0);
console.log('3000 frames and reset passed')
