"""Replace nine pelvic tissue surfaces in the offline atlas."""
import base64,json,zlib
from pathlib import Path
import numpy as np
from fusion63 import build

def indices(buf):
    x=np.frombuffer(buf,'u1').reshape(4,-1).T.copy().view('<u4').ravel().astype('i8')
    return np.cumsum((x>>1)^-(x&1)).reshape(-1,3)

def positions(buf):
    return np.cumsum(np.frombuffer(buf,'u1').reshape(2,-1).T.copy().view('<u2').reshape(3,-1),axis=1,dtype='<u2').T

def integrate():
    parts=list(build())
    s=Path('Genesis-V63-Pelvis.html').read_text()
    rest=s.split('const H=',1)[1]
    h,end=json.JSONDecoder().raw_decode(rest)
    m=h['groups']['body']
    data=s.split('id="data" type="text/plain">')[1].split('<')[0]
    raw=zlib.decompress(base64.b64decode(data))
    a,b,c=np.cumsum(h['sizes'][:3])
    pos=positions(raw[:a])
    ids=np.frombuffer(raw[a:b],'<u2')
    f=indices(raw[b:c])
    keep=~np.isin(ids[f[:,0]],[x for x,_,_ in parts])
    assert np.all(ids[f[~keep]]==ids[f[~keep,0],None])
    counts=np.r_[0,np.cumsum(keep)]*3
    for row in m['ranges']:
        i,n=row[2:4]
        row[2:4]=[int(counts[i//3]),int(counts[(i+n)//3]-counts[i//3])]
    from blood63 import fit
    fit(pos,ids,h,parts)
    vertices=[pos];labels=[ids];faces=[f[keep]]
    nv=len(pos);ni=faces[0].size
    for part,q,t in parts:
        vertices.append(q)
        labels.append(np.full(len(q),part,dtype='<u2'))
        faces.append(t+nv)
        m['ranges'].append([9,0,ni,t.size,0.,0.,3.2,1.1])
        nv+=len(q);ni+=t.size
    m.update(nv=nv,ni=ni)
    pos=np.vstack(vertices)
    f=np.vstack(faces)
    delta=np.diff(f.ravel(),prepend=0)
    qb=np.diff(pos.T,axis=1,prepend=np.zeros((3,1),dtype='<u2')).astype('<u2',order='C').view('u1').reshape(-1,2).T.tobytes()
    ib=np.concatenate(labels).astype('<u2').tobytes()
    xb=((delta<<1)^(delta>>63)).astype('<u4').view('u1').reshape(-1,4).T.tobytes()
    assert np.array_equal(indices(xb),f) and np.array_equal(positions(qb),pos)
    assert sum(r[3] for r in m['ranges'])==ni and f.max()<nv
    h['sizes'][:3]=list(map(len,[qb,ib,xb]))
    payload=base64.b64encode(zlib.compress(qb+ib+xb+raw[c:])).decode()
    s=s.replace(data,payload).replace(rest[:end],json.dumps(h,separators=(',',':'),ensure_ascii=False),1)
    def sub(old,new):
        nonlocal s
        assert s.count(old)==1,old
        s=s.replace(old,new)
    sub('const TOUR=[',r"const TOUR=[['Pelvic veins',/^(Pelvic venous ring|Vein · Gonad, right|Radial vein root · Radial 3) · /,1,-.8,.4],")
    sub("if(t=='Hip joint')","if(t=='Pelvic veins'){c=[.468,.107,3.15];d=.38}if(t=='Hip joint')")
    sub("const crops61={","const crops61={'Pelvic veins':[.468,.107,3.15,.22],")
    sub('The whole-body mesh still shows the original overlapping walls.','The 3D atlas uses the fused wall. Sections sample the same vessel paths at finer resolution.')
    sub("if(/lining|mucosa/.test(mat))","if(/inner lining$/.test(name))return enabled61('lining');if(/ · (outer|muscle) coat$/.test(name))return enabled61('wall');if(/lining|mucosa/.test(mat))")
    sub('function context61(t,p){',"""function context61(t,p){
 if(t==='Pelvic veins')return /^(Pelvic venous ring|Vein · Gonad, right|Radial vein root · Radial 3) (contents|valve )/.test(p[0]);""")
    sub('function layer61(p){',"""function layer61(p){
 if(enabled61('fluid')&&/^(Pelvic venous ring|Vein · Gonad, right|Radial vein root · Radial 3) · inner lining$/.test(p[0])&&visible(H.parts.indexOf(p)+1))return false;""")
    sub('<button id="open63">','<button id="bloodView63">Blood volume</button><button id="valveView63">Valve seats</button><button id="open63">')
    sub('function context61(t,p){',"""function pelvicMode63(blood){
 for(const [key,on] of Object.entries({fluid:blood,blood:true,wall:false,lining:false})){
  $(key+'61').setAttribute('aria-pressed',String(on))
 }
 visit(TOUR.findIndex(x=>x[0]==='Pelvic veins'));

 cam.t=[.49,.11,3.21];cam.d=.66;sync();dirty=true
}
$('bloodView63').onclick=()=>pelvicMode63(true);
$('valveView63').onclick=()=>pelvicMode63(false);
function context61(t,p){""")
    Path('Genesis-V63-Flow.html').write_text(s)
    print(nv,ni//3,len(s))
if __name__=='__main__':
    integrate()
