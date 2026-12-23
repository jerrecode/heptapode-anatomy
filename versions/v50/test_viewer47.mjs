import fs from 'node:fs';
import vm from 'node:vm';
const html=fs.readFileSync('viewer47.html','utf8');const js=html.split('<script>')[1].split('</script>')[0];
let calls=0;let els={};const handlers={};
const ctx=new Proxy({}, {get(o,k){if(k in o)return o[k];return (...args)=>{if(args.some(x=>typeof x==='number'&&!Number.isFinite(x)))throw Error('nonfinite canvas');calls++}},set(o,k,v){o[k]=v;return true}});
const values={sys:'all',focus:'body',orbit:'15',elev:'8',feet:'0',guttime:'0',resptime:'0'};
const $=id=>els[id]??(els[id]={value:values[id]??'',checked:id==='outline',width:id==='wave'?350:760,height:id==='wave'?90:660,addEventListener:(evt,cb)=>{handlers[id+':'+evt]=cb},getContext:()=>ctx,setPointerCapture:()=>{}});
let c=vm.createContext({document:{getElementById:$},Math,console});vm.runInContext(js,c);
let cases=0;
for(let sys of ['all','digestive','respiratory','vocal','circulation','neural','sensory','ink','hydraulic','excretory','reproductive']){
 $('sys').value=sys;handlers['sys:input']();cases++;
}
for(let focus of ['body','gut','lung','voice','feet']){ $('focus').value=focus;handlers['focus:change']();cases++;}
for(let k=0;k<4;k++){$('feet').value=String(k);handlers['feet:input']();cases++;}
for(let k of [0,+$('guttime').max]){$('guttime').value=String(k);handlers['guttime:input']();}
for(let k of [0,+$('resptime').max]){$('resptime').value=String(k);handlers['resptime:input']();}
if(!$('audio').src.startsWith('data:audio/wav;base64,'))throw Error('audio not set');
const report={view_cases:cases,draw_calls:calls,trace_endpoints:4,audio_data_present:true,scope:'Mock DOM/Canvas; not native browser visual or audio playback verification'};
fs.writeFileSync('viewer47_report.json',JSON.stringify(report,null,2));console.log(report);
