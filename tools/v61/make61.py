from audit61 import *
from pathlib import Path
from scipy.spatial import cKDTree
out=Path.cwd()
# Refit independent fibre chains around a common axis. Endpoints immutable.
P,A,I=tree(0); Q=P.copy()
blood=np.array([h['systems'][x[1]] in ('arterial','venous') for x in p])
idx=cKDTree(P[blood[I]])
count=accepted=0
for k,x in enumerate(p):
 if not x[0].startswith(('Fibre tract','Bridge between')):continue
 ix=np.flatnonzero(I==k);child={A[i]:i for i in ix if A[i]!=i}
 paths=[]
 for i in ix[A[ix]==ix]:
  path=[i]
  while path[-1] in child:path.append(child[path[-1]])
  paths.append(path)
 if not paths:continue
 start,endpts=P[np.array(paths)[:,[0,-1]]].mean(0)
 axis=endpts-start
 bow=np.cross(axis,[0,1,0])
 bow=bow/max(np.linalg.norm(bow),1e-8)*min(.013,np.linalg.norm(axis)*.1)
 if bow[2]<0:bow=-bow
 for path in paths:
  count+=1
  v=P[path];a,b=v[0],v[-1];t=np.linspace(0,1,len(v))[:,None]
  def score(q):
   samp=np.concatenate([q[:-1]*(1-f)+q[1:]*f for f in (0,.25,.5,.75)])
   d=idx.query(samp)[0]
   return np.maximum(.003-d,0).sum(), d.min()
  cost,clear=score(v)
  for sign in [1,-1,0]:
   c=.47*a+.53*start+.32*axis+sign*bow
   d=.47*b+.53*endpts-.32*axis+sign*bow
   curve=(1-t)**3*a+3*t*(1-t)**2*c+3*t*t*(1-t)*d+t**3*b
   trial=.55*v+.45*curve
   loss,near=score(trial)
   if loss<=cost+1e-10 and near>=min(.003,clear)-1e-9 and np.linalg.norm(trial-v,axis=1).max()<.03:
    Q[path]=trial;accepted+=1;break
print(count,accepted)
T=h['groups']['body']['tree']
g=np.rint((Q-T['lo'])/np.subtract(T['hi'],T['lo'])*65535).astype(int)
assert g.min()>=0 and g.max()<=65535
raw[offset[3]:offset[4]]=np.diff(g,axis=0,prepend=np.zeros((1,3),int)).T.astype('<u2',order='C').view('u1').reshape(-1,2).T.tobytes()
assert np.max(abs(tree(0)[0]-Q))<.00012
s=s.replace(data,base64.b64encode(zlib.compress(raw,6)).decode())
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub('<div class="row" id="tours"',"""<div class="row" id="layers61"><button id="pulse61" aria-pressed="false">Heart beat</button><button id="wall61" aria-pressed="true">Walls</button><button id="lining61" aria-pressed="true">Linings</button><button id="blood61" aria-pressed="true">Vessels</button><button id="nerve61" aria-pressed="true">Nerves</button><button id="fluid61" aria-pressed="false">Contents</button></div>
<div class="row" id="tours" """)
sub('const hex=s=>',r"""let pulse61=false;
const enabled61=k=>$(k+'61').getAttribute('aria-pressed')==='true';
function layer61(p){
 const name=p[0],sys=S[p[1]],mat=H.mats[p[2]];
 if((sys==='arterial'||sys==='venous')&&!enabled61('blood'))return false;
 if(sys==='nervous'&&mat!=='brain'&&!enabled61('nerve'))return false;
 if(/contents$/.test(name))return enabled61('fluid');
 if(/lining|mucosa/.test(mat))return enabled61('lining');
 if(!['arterial','venous'].includes(sys)&&(/^(Left|Right) (atrium|ventricle)$|^(Intake|Exhaust) sac \d$|^Lung \d$|^Voice chest$|^Resonator, (left|right)$|^Kidney, (left|right)$|^Liver, (left|right)$|coat$|outer skin$|^Eye \d sclera/.test(name)||mat==='brain'))return enabled61('wall');
 return true
}
for(const k of ['wall','lining','nerve','blood','fluid','pulse'])$(k+'61').onclick=()=>{
 $(k+'61').setAttribute('aria-pressed',!enabled61(k));pulse61=enabled61('pulse');sync()
};
const hex=s=>""")
sub('v=visible(i)||','v=(visible(i)&&layer61(p))||')
sub('function visit(i){',"""function context61(t,p){
 const n=p[0],sys=S[p[1]];
 if(t==='Heart')return (sys==='heart'&&!/^Limb/.test(n))||/^(Aorta|Cava|Vena cava|Pulmonary (vein|artery)|Coronary)/i.test(n);
 if(['Air tree','Whole lung','Air pockets','Bellows'].includes(t))return /^(Lung 1\\b|(Intake|Exhaust) sac 1\\b|Pulmonary (artery|vein) · Lung 1\\b)/.test(n);
 if(t==='Toe nerves')return /^(Toe [1-7] (arteries|veins|nerve)|Foot (arterial|venous|nerve)|Radial (nerve|vein|artery) 1\\b)/.test(n);
 if(t.startsWith('Brain'))return H.mats[p[2]]==='brain'||/^(Brain base|Optic nerve|Bridge between|Fibre tract)|fibre fans|lobe.*branches|core · .*branches/i.test(n);
 if(t==='Kidney'||t==='Liver')return n.includes(t==='Kidney'?'Kidney, left':'Liver, right')||n.toLowerCase().includes(t==='Kidney'?'kidney l ':'liver r ');
 if(t==='Voice organ')return sys==='vocal'||/^(Trachea|Voice chest|Resonator|Vocal fold)/.test(n);
 return false
}
function visit(i){""")
sub('only=new Set(q);hid.clear()',"""only=new Set(q);H.parts.forEach((p,j)=>{if(context61(t,p))only.add(j)});hid.clear()""")
sub("const TOUR=[","const TOUR=[['Bellows',/^(Intake|Exhaust) sac 1$|^Lung 1$/,1.15],")
# Identical coordinate map for triangle surfaces and encoded branch nodes.
from pump64 import motion
period, samples = motion()
sub("function setup(now){", "const cardiac64="+json.dumps(samples.round(6).tolist())+";function phase64(program,t){const z=t/"+str(period)+"%1*cardiac64.length,i=Math.floor(z),a=cardiac64[i],b=cardiac64[(i+1)%cardiac64.length];gl.uniform2f(gl.getUniformLocation(program,'beat64'),a[0]+(b[0]-a[0])*(z-i),a[1]+(b[1]-a[1])*(z-i))}function setup(now){")
warp="""uniform vec3 cycle61;
uniform vec2 beat64;
vec3 warp61(vec3 x){
 if(x.z<4.4||x.z>9.6)return x;
 vec3 y=x;
 if(cycle61.x>0. && abs(x.z-7.15)<.84){
 vec3 d=x-vec3(.035,.015,7.15);
 float atrial=beat64.x;
 float vent=beat64.y;
 float wave=mix(vent,atrial,smoothstep(-.08,.12,d.y));
 y-=vec3(.075,.055,.048)*d*wave*(1.-smoothstep(.24,.76,length(d)));
 }
 if(cycle61.y>0.){
 float upper=step(7.,x.z);
 vec3 d=x-vec3(0.,0.,mix(5.94,7.94,upper));
 float w=(1.-smoothstep(.54,.96,abs(d.z)))*(1.-smoothstep(.68,1.29,length(d.xy)));
 y+=d*vec3(.006,.006,.029)*sin(cycle61.z*.897598+upper*3.141593)*w;
 }
 return y;
}
"""
sub('const VS=', 'const warp61src='+json.dumps(warp)+';\nconst VS=')
sub('gl.shaderSource(x,s);',"""gl.shaderSource(x,t===gl.VERTEX_SHADER?s.replace('void main()',warp61src+'void main()').replace('vec4 node(', 'vec3 warp61(vec3 x);\\nvec4 node('):s);""")
sub('wp=q;wn=m;', 'q=warp61(q);wp=q;wn=m;')
sub('return vec4(p,1e-4','return vec4(warp61(p),1e-4')
sub('live?(m?.022:h?.02:0):0','0')
sub('if(live||swing)dirty=true','if(live||swing||pulse61)dirty=true')
sub('function setup(now){','let sec61=0;function setup(now){sec61=(now||0)*.001;')
for a in ['pr','pt']:
 sub('gl.uniformMatrix4fv('+('u' if a=='pr' else 'w')+'.VP',f"phase64({a},sec61);gl.uniform3f(gl.getUniformLocation({a},'cycle61'),+pulse61,+live,sec61);gl.uniformMatrix4fv("+('u' if a=='pr' else 'w')+'.VP')
sub('>Breathe</button>','>Bellows motion</button>')
sub('Drag to turn. Pinch or scroll to zoom. Tap a part.','V61 · Heart beat and Bellows motion are illustrative. Use Slice for internal detail.')
s=s.replace("Heptapod anatomy V59","Heptapod anatomy V61");s=re.sub(r'<link rel="stylesheet" href="https://fonts[^>]+>',"",s)
s=s.replace('uniform vec4 clip;', 'uniform vec4 local61;uniform vec4 clip;').replace('if(dot(wp,clip.xyz)>clip.w)discard;', 'if(local61.w>0. && distance(wp,local61.xyz)>local61.w)discard;if(dot(wp,clip.xyz)>clip.w)discard;')
sub('let sec61=0;',"""const crops61={'Heart':[.03,0,7.15,.62],'Whole lung':[.3,-.46,7.05,.78],'Air tree':[.3,-.46,7.05,.78],'Air pockets':[.3,-.46,7.05,.67],'Bellows':[.27,-.4,6.97,1.58],'Kidney':[-.36,.304,4.558,.48],'Liver':[.262,-.038,5.726,.62],'Brain wiring':[0,0,8.98,.8],'Brain blood':[0,0,8.98,.8]};
function crop61(program){gl.uniform4fv(gl.getUniformLocation(program,'local61'),(only&&tour>=0&&crops61[TOUR[tour][0]])||[0,0,0,0])}
let sec61=0;""")
for a in ('pt','pr'):
 sub('gl.uniform3f(gl.getUniformLocation('+a, 'crop61('+a+');gl.uniform3f(gl.getUniformLocation('+a)
sub("if(t==='Toe nerves')return","if(t==='Toe nerves')return /^(Limb nerve cord|Limb artery|Limb vein|Deep limb vein|Digit [1-7] central axial nerve cord)/.test(n)||")
sub("if(t==='Heart')return","if(['Heart','Air tree','Whole lung','Bellows','Air pockets'].includes(t)&&/^(Aorta|Great vein|Pulmonary |Venous ring|Arterial ring)/i.test(n))return true;if(t==='Heart')return")
sub("$('reset').onclick=()=>{cam","$('reset').onclick=()=>{for(const k of ['wall','lining','nerve','blood','fluid','pulse'])$(k+'61').setAttribute('aria-pressed',!['fluid','pulse'].includes(k));pulse61=live=false;$('live').setAttribute('aria-pressed',false);cam")
(out/'Heptapod-V61.html').write_text(s)
