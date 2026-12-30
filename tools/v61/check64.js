const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('Genesis-V64-Valves.html','utf8');
const nodes={},$=id=>nodes[id]??={selectedIndex:0,click(){this.onclick?.()}};
const ctx={$,pr:0,gl:{getUniformLocation(){},uniform3f(_,a,b,c){ctx.ap=[a,b,c]}},
  cv:{clientWidth:412,clientHeight:860},cam:{},sync(){},hid:new Set(),pulse61:false,
  H:{parts:Array(3300).fill([0,0,0,0,0,.4,.1,3.2])}};
vm.runInNewContext(html.slice(html.indexOf('const valveTrace64='),html.indexOf('let sec61=0;')),ctx);
ctx.pressure64(0);assert.equal(ctx.ap[0],.30);
$('lab64').click();
for(let k=0;k<3;k++){
 $('choose64').selectedIndex=k;$('choose64').onchange();
 assert.ok(ctx.only.has([3165,3197,3201][k]));
 let low=1,high=0;
 for(let i=0;i<600;i++){
  $('phaseSlider64').value=i;$('phaseSlider64').oninput();ctx.pressure64(1);
  low=Math.min(low,ctx.ap[k]);high=Math.max(high,ctx.ap[k]);
  assert.match($('values64').textContent,/mL\/s/);
 }
 assert.ok(low>=.09&&low<.10&&high>.60&&high<=.67);
 $('pause64').click();ctx.pressure64(0);assert.equal($('phaseSlider64').value,0);
}
console.log('1800 valve replay samples passed');
