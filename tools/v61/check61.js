const fs=require('fs'),vm=require('vm'),s=fs.readFileSync('Heptapod-V61.html','utf8');
for(let m of s.matchAll(/<script[^>]*>([\s\S]*?)<\/script>/g))if(!m[0].includes('type="text/plain"'))new vm.Script(m[1]);
const gl={VERTEX_SHADER:1,FRAGMENT_SHADER:2,createShader:t=>t,shaderSource:(t,s)=>fs.writeFileSync('./shader61-'+(j++),s),compileShader(){},getShaderParameter(){return true}};
let j=0;eval(s.slice(s.indexOf('const warp61src='),s.indexOf('const pr=gl.createProgram'))+';sh(1,VS);sh(2,FS);sh(1,VT);sh(2,FT)');
