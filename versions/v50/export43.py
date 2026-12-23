"""Generate compact GLB models and material sections using foot43 geometry."""
import json,struct
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
import foot43 as f

def tube_mesh(rings,cap=True):
    n,k,_=rings.shape;vertices=rings.reshape(-1,3).copy();tri=[]
    for i in range(n-1):
        for j in range(k):
            a=i*k+j;b=i*k+(j+1)%k
            tri.extend([(a,b,a+k),(b,b+k,a+k)])
    if cap:
        vertices=np.vstack((vertices,rings[0].mean(axis=0),rings[-1].mean(axis=0)))
        for j in range(k):
            tri.extend([(n*k,(j+1)%k,j),(n*k+1,(n-1)*k+j,(n-1)*k+(j+1)%k)])
    return vertices,np.asarray(tri,np.uint32)

def ring_mesh(inner,outer,low,high,terrain,lift=0,k=96):
    a=np.linspace(0,2*np.pi,k,endpoint=False);rings=[]
    for r,z in [(inner,low),(outer,low),(outer,high),(inner,high),(inner,low)]:
        x=r*np.cos(a);y=r*np.sin(a);rings.append(np.stack((x,y,z+terrain(x,y)+lift),axis=-1))
    v,t=tube_mesh(np.array(rings),False);return v,t

def ellipsoid(center,radii,terrain,lift=0):
    t,a=np.meshgrid(np.linspace(.001,np.pi-.001,35),np.linspace(0,2*np.pi,64,endpoint=False),indexing='ij')
    x=center[0]+radii[0]*np.sin(t)*np.cos(a);y=center[1]+radii[1]*np.sin(t)*np.sin(a);z=center[2]+radii[2]*np.cos(t)+terrain(x,y)+lift
    return tube_mesh(np.stack((x,y,z),axis=-1))

def glb(path,parts,colors=None,names=None,generator='Heptapod V43'):
    colors=f.COLORS if colors is None else colors
    names=f.MATERIALS if names is None else names
    binary=bytearray();views=[];accessors=[];meshes=[];nodes=[];materials=[]
    def add(a,target,type_,ctype):
        while len(binary)%4:binary.append(0)
        start=len(binary);binary.extend(a.tobytes());views.append(dict(buffer=0,byteOffset=start,byteLength=a.nbytes,target=target))
        item=dict(bufferView=len(views)-1,componentType=ctype,count=len(a),type=type_)
        if type_=='VEC3':item.update(min=a.min(axis=0).tolist(),max=a.max(axis=0).tolist())
        accessors.append(item);return len(accessors)-1
    for name,v,t,mat in parts:
        # Z-up model -> glTF Y-up, proper rotation; compute smooth normals.
        v=np.asarray(v,np.float32)[:,[0,2,1]];v[:,2]*=-1;t=np.asarray(t,np.uint32)
        normal=np.zeros_like(v)
        cross=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
        # Winding normals may face inward for some parts; double-sided
        # material avoids one-sided disappearance for cutaway anatomy.
        for j in range(3):np.add.at(normal,t[:,j],cross)
        mag=np.linalg.norm(normal,axis=1);normal/=np.maximum(mag,1e-20)[:,None]
        idx=add(t.ravel(),34963,'SCALAR',5125);pa=add(v,34962,'VEC3',5126);na=add(normal,34962,'VEC3',5126)
        color=colors[mat]/255.;materials.append(dict(name=names[mat],doubleSided=True,pbrMetallicRoughness=dict(baseColorFactor=[*color.tolist(),1],metallicFactor=0,roughnessFactor=.85)))
        meshes.append(dict(name=name,primitives=[dict(attributes=dict(POSITION=pa,NORMAL=na),indices=idx,material=len(materials)-1)]));nodes.append(dict(name=name,mesh=len(meshes)-1))
    doc=dict(asset=dict(version='2.0',generator=generator),scene=0,scenes=[dict(nodes=list(range(len(nodes))))],nodes=nodes,meshes=meshes,materials=materials,buffers=[dict(byteLength=len(binary))],bufferViews=views,accessors=accessors)
    j=json.dumps(doc,separators=(',',':')).encode();j+=b' '*(-len(j)%4);binary+=b'\0'*(-len(binary)%4)
    path.write_bytes(struct.pack('<4sII',b'glTF',2,12+8+len(j)+8+len(binary))+struct.pack('<II',len(j),0x4e4f534a)+j+struct.pack('<II',len(binary),0x004e4942)+binary)

def foot_parts(foot,anatomy=True):
    out=[]
    for i,d in enumerate(foot.digits):
        c=d.u.closure;vs=np.unique(np.r_[np.arange(96)/96,f.area(np.array([f.BETA,np.pi,2*np.pi-f.BETA]),c)*7/np.pi])
        T,V=np.meshgrid(np.linspace(0,1,65),vs,indexing='ij')
        rings=d.from_area(T,np.ones_like(T),V);v,t=tube_mesh(rings)
        out.append((f'digit {i+1}',v,t,6))
    if anatomy:
        h=f.H-f.support(foot.load)['compression_m'];t=foot.terrain
        for name,ri,ro,lo,hi,mat in [('cushion',f.RI,f.RO,0,h*.36,5),('cartilage',f.RI,f.RO,h*.36,h,8),('support collar',f.RI,f.RO,h,.16,9),('dorsal plate',.075,f.RO,.16,.19,9)]:
            v,tri=ring_mesh(ri,ro,lo,hi,t,foot.lift);out.append((name,v,tri,mat))
        for name,rr,mat in [('reservoir wall',(.058,.058,.032),10),('ink reservoir',(.050,.050,.024),11)]:
            v,tri=ellipsoid((0,0,.105),rr,t,foot.lift);out.append((name,v,tri,mat))
        v,tri=ring_mesh(.008,.014,.025,.105,t,foot.lift);out.append(('outlet duct wall',v,tri,10))
        v,tri=ring_mesh(.006,.013,.105,.21,t,foot.lift);out.append(('inlet duct wall',v,tri,10))
        v,tri=ring_mesh(.0001,.012,.025,.030,t,foot.lift);out.append(('closed outlet valve',v,tri,12))
    return out

def section(path,foot,side=False,n=480):
    # Bounded sampled images: sections, rather than projections.
    size=1.2 if not side else .43
    u=np.linspace(-size,size,n)
    v=np.linspace(size,-size,n) if not side else np.linspace(.25,-.035,n)
    img=np.empty((n,n,3),np.uint8)
    for i in range(0,n,16):
        x,y=np.meshgrid(u,v[i:i+16]);p=np.stack((x,np.zeros_like(x),y),axis=-1) if side else np.stack((x,y,np.full_like(x,.065)),axis=-1)
        m,_,_=foot.material(p);img[i:i+16]=f.COLORS[m]
    im=Image.fromarray(img);can=Image.new('RGB',(n,n+44),(19,24,32));can.paste(im,(0,44));draw=ImageDraw.Draw(can)
    draw.text((10,8),'Plantar hub cutaway (vertical x/z)' if side else 'Spread foot: horizontal section at z = 65 mm',fill=(240,240,240))
    draw.text((10,24),'Materials sampled from the same analytic field; SI metres',fill=(180,190,200))
    can.save(path)

def main(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    for name,u,terrain,lift in [('spread',f.Control(0,1,.82),f.flat,0),('terrain',f.Control(0,1,.82),f.uneven,0),('half_closed',f.Control(.5,1,1),f.flat,.60),('sealed',f.Control(1,1,1),f.flat,.85)]:
        foot=f.Foot([u]*7,terrain,lift,load=7000 if name in ('spread','terrain') else 0)
        glb(out/(name+'.glb'),foot_parts(foot))
    foot=f.Foot([f.Control(0,1,.82)]*7,load=7000)
    section(out/'sole_section.png',foot);section(out/'hub_section.png',foot,True)
if __name__=='__main__':
    import sys
    main(sys.argv[1] if len(sys.argv)>1 else 'models43')
