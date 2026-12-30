const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('Genesis-V63-Flow.html','utf8');
const buttons={};
const state={sync(){},cam:{},TOUR:[['Pelvic veins']],visit:i=>assert.equal(i,0),
 $:id=>buttons[id]??={setAttribute(k,v){this[k]=v}}};
vm.runInNewContext(html.slice(html.indexOf('function pelvicMode63'),html.indexOf('function context61')),state);
for(const [id,flag] of [['bloodView63',true],['valveView63',false]]){
 assert.ok(html.includes('id="'+id+'"'));
 buttons[id].onclick();
 assert.equal(buttons.fluid61['aria-pressed'],String(flag));
 assert.equal(buttons.wall61['aria-pressed'],'false');
 assert.equal(buttons.lining61['aria-pressed'],'false');
 assert.equal(buttons.blood61['aria-pressed'],'true');
}
console.log('pelvic presets passed');
