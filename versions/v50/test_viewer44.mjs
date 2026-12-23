import fs from 'node:fs';
import vm from 'node:vm';
import assert from 'node:assert/strict';
const html=fs.readFileSync(new URL('./viewer44.html',import.meta.url),'utf8');
const data=html.match(/<script id="data" type="application\/json">([\s\S]*?)<\/script>/)[1], code=html.match(/<script>\s*([\s\S]*?)<\/script>/)[1];
const byId=new Map(),tabs=['body','foot','digit','hub','flow'].map(x=>element('button',{mode:x}));let operations=0;
function element(tag='div',dataset={}){return {tag,dataset,children:[],style:{},classList:{add(){},remove(){},toggle(){}},value:'',checked:false,textContent:'',append(...x){this.children.push(...x)},replaceChildren(...x){this.children=x},add(x){this.children.push(x)},addEventListener(){},setPointerCapture(){},getBoundingClientRect(){return {width:380,height:420,left:0,top:0}},getContext(){return new Proxy({createImageData(w,h){return {data:new Uint8ClampedArray(w*h*4)}}},{get(t,k){return t[k]??(()=>{operations++})},set(t,k,v){t[k]=v;return true}})}}}
for(let m of html.matchAll(/<([a-z]+)[^>]*?\bid="([^"]+)"[^>]*>/g)){const e=element(m[1]);e.value=m[0].match(/\bvalue="([^"]+)"/)?.[1]??'';e.checked=/\bchecked\b/.test(m[0]);byId.set(m[2],e)}
byId.get('data').textContent=data;byId.get('digitpick').value='-1';
let cb;const context=vm.createContext({document:{getElementById:id=>byId.get(id)??(()=>{throw Error('missing '+id)})(),querySelectorAll:()=>tabs,createElement:tag=>element(tag),createTextNode:x=>String(x)},ResizeObserver:class{observe(){}},Option:class{},devicePixelRatio:1,requestAnimationFrame:f=>{cb=f;return 1},performance:{now:()=>0},console,Math,Set,Uint8ClampedArray});
vm.runInContext(code,context,{filename:'viewer44.html'});
function render(){const f=cb;cb=null;if(f)f(0)}
const stats={};for(const mode of ['body','foot','digit','hub','flow']){let before=operations;vm.runInContext('setmode('+JSON.stringify(mode)+')',context);render();assert(operations>before,'no drawing '+mode);stats[mode]=operations-before;if(mode==='foot'){byId.get('seal').onclick();render();byId.get('digitpick').value='1';byId.get('digitpick').onchange();byId.get('close').value='0.3';byId.get('close').oninput();render()}else if(mode==='digit'){byId.get('station').value='.97';byId.get('station').oninput();render()}else if(mode==='hub'){byId.get('load').value='65000';byId.get('load').oninput();render()}else if(mode==='flow'){byId.get('act').value='1';byId.get('act').oninput();render()}}
const report={mode_drawing_operations:stats,errors:0,scope:'Node runtime with mocked DOM/Canvas; not a visual browser render. Chromium executable unavailable.'};
fs.writeFileSync(new URL('./viewer44_report.json',import.meta.url),JSON.stringify(report,null,2));console.log(report);
