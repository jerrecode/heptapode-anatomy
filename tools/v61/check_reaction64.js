const fs=require('fs'),vm=require('vm'),assert=require('assert');
const s=fs.readFileSync('Genesis-V64-Reaction.html','utf8');
const nodes={},getElementById=k=>nodes[k]??={selectedIndex:1,value:430,showModal(){},setAttribute(k,v){this[k]=v}};
vm.runInNewContext(s.slice(s.lastIndexOf('<script>')+8,s.lastIndexOf('</script>')),{window:{},document:{getElementById},clearInterval,setInterval});
nodes.pinchBtn.onclick();
nodes.spring64.value=1;
for(let j=0;j<3;j++){
 nodes.peak.selectedIndex=j;nodes.peak.onchange();
 nodes.maxPinch.onclick();
 const old=nodes.average.textContent;nodes.spring64.value=.5;nodes.spring64.onchange();const low=parseFloat(nodes.reaction64.textContent.split("wall ")[1]);nodes.spring64.value=2;nodes.spring64.onchange();const high=parseFloat(nodes.reaction64.textContent.split("wall ")[1]);assert(Math.abs(high-4*low)<.03);assert.equal(old,nodes.average.textContent);
 assert.equal(nodes.measure.textContent.includes('Contact width'),j>0);
 for(let i=0;i<1000;i++){
 nodes.sample.value=i;nodes.sample.oninput();
 assert(!/NaN|Infinity/.test(nodes.reaction64.textContent+nodes.channel.d+nodes.measure.textContent+nodes.average.textContent));
 }
 assert(nodes.measure.textContent.includes('Center gap'))
}
console.log('3000 samples passed')
