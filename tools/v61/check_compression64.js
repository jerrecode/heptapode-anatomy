const fs=require('fs'),vm=require('vm'),assert=require('assert');
const s=fs.readFileSync('Genesis-V64-Compression.html','utf8');
const nodes={},getElementById=k=>nodes[k]??={selectedIndex:2,value:430,style:{},showModal(){},setAttribute(k,v){this[k]=v}};
vm.runInNewContext(s.slice(s.lastIndexOf('<script>')+8,s.lastIndexOf('</script>')),{document:{getElementById},clearInterval,setInterval});
nodes.openLoad64.onclick();
for(let k=0;k<3;k++){
 nodes.load64.selectedIndex=k;nodes.load64.onchange();
 for(let i=0;i<1000;i++){
 nodes.timeLoad64.value=i;nodes.timeLoad64.oninput();
 assert(nodes.vein64.r>0 && !nodes.outlet64.textContent.includes('NaN'));
 }
}
console.log('3000 samples passed')
