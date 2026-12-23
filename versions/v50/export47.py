"""Static whole body GLB. Shared meshes = seven foot instances, independent nodes.
Prior GLB assets retained; no redundant vertex duplication for repeated feet.
"""
import json,struct,copy,resource,time
from pathlib import Path
from collections import defaultdict
import numpy as np
from whole47 import Organism
from export43 import tube_mesh,glb
from export45 import tube
from vascular45 import routes
from limb_frame44 import frame
def lowell(c,r):
    a,t=np.meshgrid(np.arange(12)*2*np.pi/12,np.linspace(.001,np.pi-.001,8))
    return tube_mesh(np.stack((np.sin(t)*np.cos(a),np.sin(t)*np.sin(a),np.cos(t)),axis=-1)*np.asarray(r)+np.asarray(c))
def lowtube(a,b,r):
    a,b=np.array(a),np.array(b)
    if np.linalg.norm(b-a)<1e-10:return None
    return tube(np.stack((a,b)),r,k=8)
def classify(p):
    if 'system' in p:return p['system']
    n=p['name'];m=p['mat']
    if 'ink' in n or 'pigment gland' in n:return 'ink'
    if any(x in n for x in ('artery','vein','pump','bloodcap')):return 'circulation'
    if 'hydraulic' in n:return 'hydraulic'
    if any(x in n for x in ('ureter','filter')):return 'excretory'
    if 'gonad' in n:return 'reproductive'
    if any(x in n for x in ('eye','retina','lens','ear','olfactory','taste','pheromone','infrared','auditory')):return 'sensory'
    if 'nerve' in n or 'cognitive' in n:return 'neural'
    return 'support and tissue'
def make_trunk(org,path):
    groups=defaultdict(list);b=org.b
    for p in b.P:
        mesh=lowell(p['c'],p['r']) if p['kind']=='ell' else lowtube(p['a'],p['b'],p['r'])
        if mesh:groups[(classify(p),p['mat'])].append(mesh)
    def combine(name,mat,ls):
        verts=[];faces=[];index=0
        for v,f in ls:verts.append(v);faces.append(f+index);index+=len(v)
        return name,np.concatenate(verts),np.concatenate(faces),mat
    parts=[combine(f'{system} | {b.M[mat]["name"]}',mat,ls) for (system,mat),ls in groups.items()]
    # Named outer mantle and limbs, removable when viewing internal anatomy.
    z=np.linspace(2.7,10.06,50);rx,ry=b.radii(z);t=np.arange(48)*2*np.pi/48
    mantle=np.stack((rx[:,None]*np.cos(t),ry[:,None]*np.sin(t),np.broadcast_to(z[:,None],(len(z),len(t)))),axis=-1)
    parts.append(('Exterior mantle (hide for cutaway)',*tube_mesh(mantle),b.I['skin']))
    for j in range(7):
        p,et,n,r=frame(j);ang=np.arange(20)*2*np.pi/20
        rings=p[:,None]+r[:,None,None]*(np.cos(ang)[None,:,None]*et+np.sin(ang)[None,:,None]*n[:,None])
        parts.append((f'Exterior limb {j+1}',*tube_mesh(rings),b.I['skin']))
        # Per-foot connector is j-specific, shared hub ring is not.
        for kind,g in enumerate(routes(j,org.controls[j])):
            q=g['feed']+np.r_[org.centers[j],0.];parts.append((f'Foot {j+1} {["arterial","venous"][kind]} join',*tube(q,.005625,12),int(org.map[16 if kind==0 else 18])))
    c=np.array([[int(m['color'][i:i+2],16) for i in (1,3,5)] for m in b.M]);n=[m['name'] for m in b.M]
    glb(path,parts,c,n,'Heptapod V47 trunk')
def read(path):
    raw=Path(path).read_bytes();magic,v,num=struct.unpack_from('<4sII',raw)
    assert magic==b'glTF' and v==2 and num==len(raw)
    size=struct.unpack_from('<I',raw,12)[0];doc=json.loads(raw[20:20+size]);return doc,raw[28+size:]
def combine_glbs(target,sources):
    doc={'asset':{'version':'2.0','generator':'Heptapod Genesis V47'},'scene':0,'scenes':[{'nodes':[]}],'nodes':[],'meshes':[],'materials':[],'buffers':[],'bufferViews':[],'accessors':[]}
    data=bytearray()
    for path,translations,pred in sources:
        d,raw=read(path);base={k:len(doc[k]) for k in ('bufferViews','accessors','meshes','materials','nodes')}
        off=len(data);data.extend(raw);data.extend(b'\0'*(-len(data)%4))
        for view in d['bufferViews']:
            v=copy.deepcopy(view);v['byteOffset']=v.get('byteOffset',0)+off;doc['bufferViews'].append(v)
        for ac in d['accessors']:
            v=copy.deepcopy(ac);v['bufferView']+=base['bufferViews'];doc['accessors'].append(v)
        doc['materials']+=d['materials']
        for mesh in d['meshes']:
            v=copy.deepcopy(mesh)
            for p in v['primitives']:
                p['attributes']={k:x+base['accessors'] for k,x in p['attributes'].items()};p['indices']+=base['accessors'];p['material']+=base['materials']
            doc['meshes'].append(v)
        for j,t in enumerate(translations):
            children=[]
            for n in d['nodes']:
                if not pred(n['name']):continue
                node=copy.deepcopy(n);node['mesh']+=base['meshes'];children.append(len(doc['nodes']));doc['nodes'].append(node)
            if len(translations)>1:
                root=dict(name=f'Foot {j+1} — {Path(path).stem}',translation=[float(t[0]),0,-float(t[1])],children=children)
                doc['scenes'][0]['nodes'].append(len(doc['nodes']));doc['nodes'].append(root)
            else:doc['scenes'][0]['nodes']+=children
    doc['buffers']=[dict(byteLength=len(data))]
    s=json.dumps(doc,separators=(',',':')).encode();s+=b' '*(-len(s)%4)
    Path(target).write_bytes(struct.pack('<4sII',b'glTF',2,28+len(s)+len(data))+struct.pack('<II',len(s),0x4e4f534a)+s+struct.pack('<II',len(data),0x004e4942)+data)
    d,raw=read(target);assert len(raw)>=d['buffers'][0]['byteLength'];used=[n['mesh'] for n in d['nodes'] if 'mesh'in n];assert max(used)<len(d['meshes']);assert all(v.get('byteOffset',0)+v['byteLength']<=len(raw) for v in d['bufferViews'])
    tri=lambda i:sum(d['accessors'][p['indices']]['count']//3 for p in d['meshes'][i]['primitives'])
    return dict(bytes=Path(target).stat().st_size,unique_meshes=len(d['meshes']),mesh_instances=len(used),visual_triangles=sum(tri(i) for i in used),unique_triangle_data=sum(tri(i) for i in set(used)),nodes=len(d['nodes']),scope='Static spread/rest pose, instanced foot layers, not a boolean-union mesh; mantle removable. V46 mapped tissue paths represented by mesh tubes (width illustrative).')
if __name__=='__main__':
    start=time.perf_counter();org=Organism();p=Path('models47');p.mkdir(exist_ok=True)
    trunk=p/'temporary_trunk.glb';make_trunk(org,trunk)
    out=p/'whole_body.glb';r=combine_glbs(out,[(trunk,[(0,0)],lambda name:True),('models45/spread_vascular_cutaway.glb',org.centers,lambda name:' feed ' not in name),('models46/spread_neuromuscular.glb',org.centers,lambda name:'skin envelope' not in name)])
    trunk.unlink();r.update(peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,elapsed_s=time.perf_counter()-start);Path('export47_report.json').write_text(json.dumps(r,indent=2));print(r)
