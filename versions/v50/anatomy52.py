"""V52 proposed anatomical graph and schematic geometry; SI metres. Not a collision-certified replacement."""
import json, math
from pathlib import Path
import numpy as np
from export47 import lowell, lowtube
from export43 import glb
ROOT=Path(__file__).resolve().parent
N={}; E=[]
def node(n,s,p,r):
 N[n]=dict(system=s,p=list(p),r=list(r));return n
def edge(a,b,s,r=.018):
 assert a in N and b in N and a!=b; E.append(dict(a=a,b=b,system=s,r=r))
def chain(ns,s,r=.018):
 for a,b in zip(ns,ns[1:]):edge(a,b,s,r)
def make():
 N.clear();E.clear()
 def n(k,s,p,r=(.08,.08,.08)):return node(k,s,p,r)
 n('brain','neural',(0,0,8.7),(.48,.35,.55));n('heart','blood',(0,0,6.6),(.36,.28,.45))
 n('arterial trunk','blood',(.15,0,6.1));n('venous trunk','blood',(-.15,0,6.1));edge('heart','arterial trunk','artery')
 for side in [-1,1]:
  k=str(side);x=side*.66
  ns=[n(k+' '+a,'gas',(x,y,z),r) for a,y,z,r in [('intake',-.65,7.8,(.08,.08,.08)),('bellows',-.38,7.7,(.28,.22,.38)),('reservoir',0,8.0,(.25,.25,.4)),('fibro lung',.25,7.1,(.32,.24,.55)),('exhaust',.65,7.8,(.08,.08,.08))]];chain(ns,'gas',.045)
  chain(['venous trunk',ns[3],'heart'],'pulmonary',.045)
  for i in range(12):
   f=n(k+f' exchange lamella {i}','gas',(x+.18*math.cos(i*math.tau/12),.25+.13*math.sin(i*math.tau/12),7.1),(.025,.025,.32));edge(ns[3],f,'gas',.012)
 n('pressure chamber','gas',(0,-.35,7.7),(.24,.22,.34));n('vocal organ','vocal',(0,-.48,7.05),(.17,.18,.23));n('vocal outlet','gas',(0,-.85,7.05));n('bypass outlet','gas',(.3,-.78,7.4));chain(['1 reservoir','pressure chamber','vocal organ','vocal outlet'],'gas',.04);edge('pressure chamber','bypass outlet','gas',.035)
 gut=[('mouth',(0,-.57,4.35)),('oral cavity',(0,-.34,4.55)),('esophagus',(0,-.28,5.1)),('stomach 1',(-.35,-.25,5.65)),('stomach 2',(.0,-.25,5.95)),('stomach 3',(.4,-.23,5.6)),('small intestine',(.35,.15,5.1)),('large intestine',(-.3,.24,4.8)),('rectum',(-.18,.37,4.35)),('anus',(-.18,.53,4.12))]
 for k,p in gut:n(k,'digestive',p,(.17,.13,.19) if 'stomach' in k or 'intestine' in k else (.08,.08,.1))
 chain([k for k,p in gut],'digestive',.045)
 for k,p in [('liver',(-.65,.15,6)),('bile reservoir',(-.45,.25,5.7)),('kidney L',(-.5,.25,5.35)),('kidney R',(.5,.25,5.35)),('bladder',(.15,.25,4.6)),('urinary exit',(.18,.53,4.12)),('gonad L',(-.43,0,4.65)),('gonad R',(.43,0,4.65)),('reproductive duct',(0,.32,4.4)),('reproductive exit',(0,.51,4.18))]:n(k,'excretory' if k.startswith(('kidney','bladder','urinary')) else 'reproductive' if k.startswith(('gonad','reproductive')) else 'digestive',p)
 chain(['liver','bile reservoir','small intestine'],'digestive');chain(['kidney L','bladder','urinary exit'],'excretory');edge('kidney R','bladder','excretory');chain(['gonad L','reproductive duct','reproductive exit'],'reproductive');edge('gonad R','reproductive duct','reproductive')
 for i,k in enumerate(['vision','olfaction','pheromone','hearing','gyroscope','infrared','magnetic']):
  a=i*math.tau/7;n(k,'sensory',(.85*math.cos(a),.48*math.sin(a),8.35),(.11,.08,.12));edge(k,'brain','neural')
 for i in range(7):
  a=-math.pi/2+i*math.tau/7;root=(.53*math.cos(a),.53*math.sin(a),4.15);foot=(2.0*math.cos(a),2.0*math.sin(a),.2)
  prev=None
  for j in range(5):
   t=j/4;p=tuple((1-t)*np.array(root)+t*np.array(foot));k=n(f'limb{i}.knot{j}','neural',p,(.065,.065,.09));
   if prev:edge(prev,k,'neural',.025)
   else:edge('brain',k,'neural',.035)
   prev=k
   for side in [-1,1]:n(f'limb{i}.muscle{j}.{side}','muscle',(p[0]+side*.12,p[1],p[2]),(.08,.08,.19))
  n(f'limb{i}.ink','ink',foot,(.07,.07,.045));n(f'limb{i}.hydraulic','hydraulic',(foot[0],foot[1],.32),(.09,.09,.07));edge(f'limb{i}.hydraulic',f'limb{i}.ink','hydraulic')
  for d in range(7):
   b=d*math.tau/7;p=(foot[0]+.18*math.cos(b),foot[1]+.18*math.sin(b),.12);k=n(f'limb{i}.digit{d}','muscle',p,(.045,.045,.06));edge(prev,k,'neural',.009)
 for i in range(7):edge(f'limb{i}.knot0',f'limb{(i+1)%7}.knot0','neural',.025)
 # Distinct arterial and venous terminal branches, grouped by limb or organ.
 targets=[k for k,v in N.items() if v['system'] not in ('blood',) and 'outlet' not in k and 'exit' not in k and k!='anus']
 for i in range(7):
  k=f'limb{i}';p=N[k+'.knot0']['p'];n(k+'.artery','blood',(p[0]+.05,p[1],p[2]));n(k+'.vein','blood',(p[0]-.05,p[1],p[2]));edge('arterial trunk',k+'.artery','artery',.035);edge(k+'.vein','venous trunk','vein',.035)
 for k in targets:
  prefix=k.split('.')[0];a=prefix+'.artery' if prefix.startswith('limb') else 'arterial trunk';v=prefix+'.vein' if prefix.startswith('limb') else 'venous trunk';edge(a,k,'artery',.009);edge(k,v,'vein',.011)
  if N[k]['system'] not in ('neural','sensory') and not k.startswith('limb'):edge('brain',k,'neural',.009)
 return targets

def main():
 targets=make(); systems=sorted({v['system'] for v in N.values()}|{e['system'] for e in E});colors=np.array([[int(x[i:i+2],16) for i in (0,2,4)] for x in ['cf5555','aa5555','c88e54','d5a94d','63b3c2','4a9cbb','775b99','bb7777','dfc16a','bd7eac','8ac4a3','486db1','9a7d56','808080']][:len(systems)]);parts=[]
 for k,v in N.items():parts.append((k,*lowell(v['p'],v['r']),systems.index(v['system'])))
 for e in E:
  m=lowtube(N[e['a']]['p'],N[e['b']]['p'],e['r']);
  if m:parts.append((e['a']+' -> '+e['b'],*m,systems.index(e['system'])))
 glb(ROOT/'anatomy52_overlay.glb',parts,colors,systems,'V52 schematic anatomy')
 # graph reachability for directed blood paths
 def reach(start,allowed):
  seen={start};todo=[start]
  while todo:
   a=todo.pop()
   for e in E:
    if e['a']==a and e['system'] in allowed and e['b'] not in seen:seen.add(e['b']);todo.append(e['b'])
  return seen
 assert set(targets)<=reach('heart',{'artery'})
 assert all('heart' in reach(k,{'vein','pulmonary'}) for k in targets)
 data=dict(nodes=N,edges=E,perfused_targets=len(targets),status='schematic; no collision or physiological validation');(ROOT/'anatomy52.json').write_text(json.dumps(data));print(len(N),len(E),len(targets))
if __name__=='__main__':main()
