import fs from 'node:fs';import vm from 'node:vm';import assert from 'node:assert/strict';
const html=fs.readFileSync(new URL('./viewer46.html',import.meta.url),'utf8'),data=html.match(/<script id="data" type="application\/json">([\s\S]*?)<\/script>/)[1],code=html.match(/<script>\s*([\s\S]*?)<\/script>/)[1];let calls=0;const els=new Map();
function elem(){return {value:'',checked:false,children:[],style:{},textContent:'',append(...x){this.children.push(...x)},add(x){this.children.push(x)},replaceChildren(){this.children=[]},setPointerCapture(){},getBoundingClientRect(){return {width:380,height:350}},getContext(){return new Proxy({},{get(t,k){return t[k]??(()=>{calls++})},set(t,k,v){t[k]=v;return true}})}}}
for(let m of html.matchAll(/<([a-z]+)[^>]*?\bid="([^"]+)"[^>]*>/g)){const e=elem();e.checked=/\bchecked\b/.test(m[0]);e.value=m[0].match(/\bvalue="([^"]+)"/)?.[1]??'';els.set(m[2],e)}
els.get('data').textContent=data;
let ctx=vm.createContext({document:{getElementById:id=>els.get(id),createElement:()=>elem()},Option:class{},ResizeObserver:class{observe(){}},devicePixelRatio:1,console,Math});vm.runInContext(code,ctx);
let err=vm.runInContext(`(()=>{let e=0;for(let check of DATA.checks){let d=mapper(check.q,check.j);check.p.forEach((v,i)=>{let p=d.map(v);e=Math.max(e,...p.map((x,j)=>Math.abs(x-check.xyz[i][j])))})}return e})()`,ctx);
assert(err<1e-6,'geometry map '+err);
for(let f=0;f<7;f++)for(let j=0;j<7;j++){els.get('foot').value=String(f);els.get('digit').value=String(j);els.get('frame').value=String((f*7+j)%36);els.get('frame').oninput();assert(els.get('force').textContent.endsWith(' N'));assert(els.get('bars').children.length===6)}
for(let i=0;i<36;i++){els.get('frame').value=String(i);els.get('frame').oninput()}
for(let id of ['whole','single','top','side','rotate','prev','next'])els.get(id).onclick();assert(calls>1000);
const r={selected_digit_cases:49,timeline_frames:36,oracle_points:100,max_geometry_error_m:err,draw_calls:calls,errors:0,scope:'JS mock DOM/Canvas execution and Python geometry oracle; browser visuals not verified'};fs.writeFileSync(new URL('./viewer46_report.json',import.meta.url),JSON.stringify(r,null,2));console.log(r);
