// Exercise panel handlers with a mock canvas in Node.
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const html=fs.readFileSync('Genesis-V63-Pelvis.html','utf8');
const panel=html.split('<dialog id="pelvis63"')[1].split('<script>')[1].split('</script>')[0];
let pixels=0;
const ctx={fillRect(x,y,w){if(w===2)pixels++},fillText(){},arc(){},beginPath(){},fill(){}};
const nodes={};
const document={createElement:()=>({}),getElementById:id=>nodes[id]??={
 value:id==='plane63'?1:0,getContext:()=>ctx,showModal(){},buttons:[],append(b){this.buttons.push(b)}
}};
vm.runInNewContext(panel,{document,atob});
nodes.open63.onclick();
assert.equal(nodes.marks63.buttons.length,4);
for(let axis=0;axis<3;axis++){
 nodes.plane63.value=axis;
 nodes.plane63.onchange();
 for(const button of nodes.marks63.buttons){
   pixels=0;
   button.onclick();
   assert.ok(pixels>0);
   assert.equal(nodes.mm63.textContent[0],'XYZ'[axis]);
 }
}
nodes.pelvis63.onclose();
nodes.open63.onclick();
console.log('12 sections and reopen passed');
