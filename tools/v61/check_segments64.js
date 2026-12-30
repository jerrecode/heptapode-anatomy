const fs=require('fs'),vm=require('vm'),assert=require('assert');
const s=fs.readFileSync('Genesis-V64-Segments.html','utf8');
const nodes={},getElementById=k=>nodes[k]??={selectedIndex:1,value:430,showModal(){},setAttribute(k,v){this[k]=v}};
vm.runInNewContext(s.slice(s.lastIndexOf('<script>')+8,s.lastIndexOf('</script>')),{window:{},document:{getElementById},clearInterval,setInterval});
nodes.pinchBtn.onclick();
for(let mode=0;mode<2;mode++){nodes.mode64.selectedIndex=mode;nodes.mode64.onchange();
for(let j=0;j<3;j++){
 nodes.peak.selectedIndex=j;nodes.peak.onchange();
 nodes.maxPinch.onclick();
 assert(nodes.average.textContent.includes(mode?"shared / segments":"segments / shared"));
 assert.equal(nodes.measure.textContent.includes('Contact width'),j>0);
 for(let i=0;i<1000;i++){
 nodes.sample.value=i;nodes.sample.oninput();
 assert.equal(nodes.reaction64.textContent.includes("Pressure (kPa)"),mode===0);
 assert(!/NaN|Infinity/.test(nodes.reaction64.textContent+nodes.channel.d+nodes.measure.textContent+nodes.average.textContent));
 }
 assert(nodes.measure.textContent.includes('Center gap'))
}
}
console.log('6000 samples passed')
