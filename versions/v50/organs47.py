"""Original speculative organ atlas. SI metres. Named paths shared by geometry and physiology.
All interfaces are explicit; material ownership is not proof of clearance.
"""
import numpy as np, math, re, json, importlib
from pathlib import Path
import anatomy44 as old
b=old.b
TA=2*np.pi
def rad(j,r,z,offset=0):
    a=j*TA/7+offset
    return np.array([r*np.cos(a),r*np.sin(a),z])
def normrad(j,f,z,offset=0):
    a=j*TA/7+offset;rx,ry=b.radii(z)
    return np.array([rx*f*np.cos(a),ry*f*np.sin(a),z])
def route_length(q):return float(np.linalg.norm(np.diff(q,axis=0),axis=1).sum())
def former(n):
    return bool(re.match(r'^(stomach|feeding esophagus|intestine\d|vocal pressure sac|axial acoustic duct|resonator\d|oscillator\d|tensioner\d|tension tendon\d|swell\d|valve\d)|^radial\d+\.(airway\d|aircap\d|bloodcap\d|exchange\d|bellows|digestive gland)',n))
class Atlas:
    def __init__(self):
        self.items=[];self.edges=[];self.openings=[];self.geometry=[]
    def ell(self,n,system,mat,c,r):
        self.items.append(dict(name=n,system=system,kind='ell',material=mat,c=list(c),r=list(r)))
    def path(self,n,system,mat,q,r):
        q=np.array(q,float)
        if np.any(np.linalg.norm(np.diff(q,axis=0),axis=1)<1e-8): raise ValueError(n)
        self.items.append(dict(name=n,system=system,kind='path',material=mat,q=q.tolist(),r=r))
    def chamber(self,n,s,wall,fluid,c,r,thick,lining=None):
        self.ell(n+'.wall',s,wall,c,r)
        if lining:
            self.ell(n+'.lining',s,lining,c,np.array(r)-thick*.7)
        self.ell(n+'.lumen',s,fluid,c,np.array(r)-thick)
        self.geometry.append(dict(id=n,system=s,kind='chamber',center=list(c),lumen_m3=float(4*np.pi/3*np.prod(np.array(r)-thick))))
    def tube(self,n,s,wall,fluid,q,r,thick,lining=None):
        self.path(n+'.wall',s,wall,q,r)
        if lining:self.path(n+'.lining',s,lining,q,r-thick*.7)
        self.path(n+'.lumen',s,fluid,q,r-thick)
        self.geometry.append(dict(id=n,system=s,kind='tube',start=list(q[0]),end=list(q[-1]),length_m=route_length(q),lumen_m3=float(np.pi*(r-thick)**2*route_length(q))))
    def link(self,x,y,kind):self.edges.append(dict(source=x,target=y,kind=kind))
    def port(self,n,s,point,inside,r):self.openings.append(dict(id=n,system=s,point=list(point),inside=list(inside),radius_m=r))
def make():
    a=Atlas();D='digestive';R='respiratory';V='vocal'
    gut=lambda n,c,r,t:a.chamber(n,D,'digestive wall','digestive contents',c,r,t,'mucosa')
    duct=lambda n,q,r,t:a.tube(n,D,'digestive wall','digestive contents',q,r,t,'mucosa')
    # Basal ingestion; throat, crop, gizzard, sorting caecum, folded absorptive
    # intestine and terminal rectal opening separated from respiratory ports.
    duct('gut.esophagus',[[0,0,2.69],[0,0,3.55],[0,0,3.95]],.073,.014)
    gut('gut.crop',(0,0,3.66),(.105,.077,.17),.013)
    gut('gut.stomach',(0,.045,4.30),(.185,.115,.33),.023)
    duct('gut.pylorus',[[0,.015,4.46],[.06,.08,4.65],[.14,.085,4.76]],.042,.009)
    gut('gut.caecum',(.15,.085,4.83),(.095,.075,.115),.012)
    # spiral with separated turns (vertical pitch 0.30 m > tube diameter).
    theta=np.linspace(0,6*np.pi,109)
    q=np.column_stack((.15*np.cos(theta),.090+.115*np.sin(theta),4.90+.88*theta/(6*np.pi)))
    duct('gut.intestine',q,.039,.009)
    # Connect last turn to rectal channel, keep anal and feeding openings distinct.
    duct('gut.rectum',[q[-1],[.18,.22,5.84],[.28,.37,5.86],[.32,.62,5.86],[.32,.79,5.86]],.036,.009)
    a.port('gut.mouth',D,[0,0,2.69],[0,0,2.75],.059)
    a.port('gut.anus',D,[.32,.79,5.86],[.32,.62,5.86],.027)
    # Digestive gland lobules clustered near caecum; ducted, not distributed
    # seven disconnected masses. Repeated secretory alveoli are coarse proxies.
    for k in range(7):
        phi=k*TA/7;c=np.array([.15+.112*np.cos(phi),.085+.095*np.sin(phi),4.80])
        a.ell(f'gut.gland{k}',D,'gland',c,[.034,.032,.069])
        a.tube(f'gut.glandduct{k}',D,'digestive wall','digestive contents',[c,[.15,.085,4.83]],.014,.004,'mucosa')
        a.link(f'gut.gland{k}','gut.caecum','enzyme secretion')
    for x,y in zip(['gut.mouth','gut.esophagus','gut.crop','gut.stomach','gut.pylorus','gut.caecum','gut.intestine','gut.rectum'],['gut.esophagus','gut.crop','gut.stomach','gut.pylorus','gut.caecum','gut.intestine','gut.rectum','gut.anus']):a.link(x,y,'digesta')
    # Seven independently valve-driven pumping + exchange units.
    for j in range(7):
        n=f'resp.{j}'
        c0=normrad(j,.38,6.45);c1=normrad(j,.38,7.15);c2=normrad(j,.38,7.85)
        er=c1.copy();er[2]=0;er/=np.linalg.norm(er);et=np.cross([0,0,1.],er)
        def local(x,y,z):return c1+x*er+y*et+np.array([0,0,z])
        air=lambda label,c,r,t:a.chamber(n+label,R,'muscle','gas',c,r,t,'elastic membrane')
        air('.in_bellows',c0,[.105,.09,.19],.012)
        air('.out_bellows',c2,[.105,.09,.19],.012)
        a.ell(n+'.exchange',R,'exchange tissue',c1,[.105,.09,.24])
        t0=normrad(j,.97,6.43,.04);t1=normrad(j,1.08,6.43,.04)
        a.tube(n+'.inlet',R,'airway wall','gas',[t1,t0,c0],.025,.006,'mucosa')
        a.port(n+'.inlet_port',R,t1,t0,.019)
        a.tube(n+'.infeed',R,'airway wall','gas',[c0,c1+[0,0,-.17]],.028,.006)
        a.tube(n+'.outfeed',R,'airway wall','gas',[c1+[0,0,.17],c2],.028,.006)
        # 12 parallel respiratory microchannels and adjacent representative
        # blood channels, with common inlet and outlet headers.
        for k in range(12):
            i=k%4;l=k//4;ox=(i-1.5)*.032;oy=(l-1)*.030
            p=local(ox,oy,-.16);q=local(ox,oy,.16)
            a.tube(n+f'.air{k}',R,'airway wall','gas',[c1+[0,0,-.17],p,q,c1+[0,0,.17]],.006,.0015)
            # Blood channels use a staggered lattice, ending short of
            # the air manifolds. Side branches at z +/-0.13 avoid gas rows.
            lower=local(ox+.010,oy+.010,-.13);upper=local(ox+.010,oy+.010,.13)
            start=local(.078,oy+.010,-.13);end=local(.078,oy+.010,.13)
            a.tube(n+f'.capillary{k}',R,'venous wall','blood',[start,lower,upper,end],.0025,.0005)
            a.link(n+'.pulmonary_supply', n+f'.capillary{k}', 'blood')
            a.link(n+f'.capillary{k}',n+'.pulmonary_return','blood')
        # Shared headers and separate venous-feed pump/arterial return.
        lower=local(.078,.010,-.13);upper=local(.078,.010,.13)
        a.tube(n+'.blood_in_header',R,'venous wall','blood',[lower-.03*et,lower+.03*et],.004,.0008)
        a.tube(n+'.blood_out_header',R,'arterial wall','blood',[upper-.03*et,upper+.03*et],.004,.0008)
        in_trunk=normrad(j,.62,7.07,.15);out_trunk=normrad(j,.62,7.50,-.15)
        pump=(in_trunk+lower)/2
        a.chamber(n+'.pulmonary_pump',R,'muscle','blood',pump,[.035,.030,.045],.006)
        a.tube(n+'.pulmonary_supply',R,'venous wall','blood',[in_trunk,pump,lower],.008,.0018)
        a.tube(n+'.pulmonary_return',R,'arterial wall','blood',[upper,out_trunk],.008,.0018)
        a.link(f'radial{j}.vein9',n+'.pulmonary_pump','blood')
        a.link(n+'.pulmonary_pump',n+'.pulmonary_supply','blood')
        a.link(n+'.pulmonary_return',f'radial{j}.artery9','blood')
        upper=normrad(j,1.08,7.86,.04);through=normrad(j,.97,7.86,.04)
        a.tube(n+'.exhaust',R,'airway wall','gas',[c2,through,upper],.025,.006,'mucosa')
        a.port(n+'.outlet_port',R,upper,through,.019)
        for x,y in zip(['inlet_port','inlet','in_bellows','exchange','out_bellows','exhaust'],['inlet','in_bellows','exchange','out_bellows','exhaust','outlet_port']):a.link(n+'.'+x,n+'.'+y,'air')
        # Vocal branches depart post-exchange bellows and converge in axial header.
        a.tube(n+'.voicefeed',V,'airway wall','gas',[c2,normrad(j,.20,8.11),*([[-.10,-.12,8.12]] if j==5 else []),[0,.045,8.12]],.021,.004)
        a.link(n+'.out_bellows','voice.header','controlled air')
    # Common phonation, on separate route above gut. Air exits at side of
    # upper mantle below brain; avoid a duct through cognitive tissue.
    a.chamber('voice.header',V,'elastic membrane','gas',[0,.045,8.12],[.105,.075,.095],.012)
    a.tube('voice.trachea',V,'airway wall','gas',[[0,.045,8.12],[0,.055,8.30],[0,.075,8.54],[0,.10,8.76],[0,.38,8.80],[0,.79,8.80]],.047,.009,'mucosa')
    a.port('voice.outlet',V,[0,.79,8.8],[0,.38,8.8],.038)
    # Two opposed oscillator pairs at one shared tracheal segment, and two
    # adjustable side cavities plus impact oscillator. Display open rest gap.
    for k,z in enumerate([8.30,8.44]):
        for s in [-1,1]:
            a.ell(f'voice.fold{k}.{s}',V,'vocal membrane',[s*.033,.065,z],[.016,.031,.028])
            a.ell(f'voice.tension{k}.{s}',V,'muscle',[s*.075,.065,z],[.026,.035,.044])
            a.path(f'voice.tendon{k}.{s}',V,'tendon',[[s*.045,.065,z],[s*.075,.065,z]],.007)
    for k,x in enumerate([-.16,.16]):
        z=8.57;center=[x,.12,z]
        a.chamber(f'voice.resonator{k}',V,'elastic membrane','gas',center,([.091,.066,.115] if k==0 else [.076,.053,.092]),.009)
        a.tube(f'voice.neck{k}',V,'airway wall','gas',[[0,.08,z],center],(.020 if k==0 else .018),.004)
        a.link('voice.trachea',f'voice.resonator{k}','bidirectional acoustic')
    a.ell('voice.impact reed',V,'cartilage',[.045,.17,8.76],[.021,.025,.040])
    a.ell('voice.impact cushion',V,'elastic membrane',[.065,.17,8.76],[.014,.030,.044])
    a.link('voice.header','voice.trachea','air');a.link('voice.trachea','voice.outlet','air')
    return a
def detailed_tissues(a):
    # Representative circular/longitudinal muscle and mucosal ridges in the
    # intestinal wall. Local frame follows the helix, avoiding center lumen.
    p=next(x for x in a.items if x['name']=='gut.intestine.wall')
    q=np.asarray(p['q']);t=np.gradient(q,axis=0);t/=np.linalg.norm(t,axis=1)[:,None]
    n=np.cross(t,[0,0,1.]);n/=np.linalg.norm(n,axis=1)[:,None];v=np.cross(t,n)
    for i in range(3,len(q)-3,4):
        ang=np.linspace(0,2*np.pi,25)
        ring=q[i]+.035*(np.cos(ang)[:,None]*n[i]+np.sin(ang)[:,None]*v[i])
        a.path(f'gut.circular_muscle{i}', 'digestive','muscle',ring,.0015)
        # Representative mucosal folds, not individual villi.
        for k in range(6):
            theta=k*2*np.pi/6;u=np.cos(theta)*n[i]+np.sin(theta)*v[i]
            a.path(f'gut.mucosal_fold{i}.{k}','digestive','mucosa',[q[i]+.031*u,q[i]+.025*u],.0013)
    for k in range(8):
        theta=k*2*np.pi/8;u=np.cos(theta)*n+np.sin(theta)*v
        a.path(f'gut.longitudinal_muscle{k}','digestive','muscle',q+.035*u,.0012)
    for k in range(2):
        theta=(k*2-1)*np.pi/2;u=np.cos(theta)*n+np.sin(theta)*v
        a.path(f'gut.mesenteric_collector{k}','digestive','blood',q+.0365*u,.0014)
    # Leaflets model open reference-state folds resting near tube walls.
    # Actual valve motion is represented by ideal one-way flow constraints.
    for j in range(7):
        for name in ['inlet','infeed','outfeed','exhaust','voicefeed']:
            p=next(x for x in a.items if x['name']==f'resp.{j}.{name}.wall')
            q=np.asarray(p['q']);d=q[1]-q[0];L=np.linalg.norm(d);d/=L
            c=q[0]+d*min(.065,L*.58);u=np.cross(d,np.eye(3)[np.argmin(abs(d))]);u/=np.linalg.norm(u)
            r=p['r']
            for side in [-1,1]:
                a.path(f'resp.{j}.{name}.valve_leaflet{side}',p['system'],'valve leaflet',[c+side*.79*r*u-d*.007,c+side*.72*r*u+d*.007],.0018)
        # Seven active diaphragm-like annular muscle bands around each
        # bellows attachment. Their orientation is schematic.
        for name in ['in_bellows','out_bellows']:
            p=next(x for x in a.items if x['name']==f'resp.{j}.{name}.wall');c=np.array(p['c']);rr=np.array(p['r'])
            ang=np.linspace(0,2*np.pi,33)
            for k,zz in enumerate([-.095,0,.095]):
                f=np.sqrt(1-(zz/rr[2])**2)*.98
                ring=c+np.column_stack((rr[0]*f*np.cos(ang),rr[1]*f*np.sin(ang),np.full(len(ang),zz)))
                a.path(f'resp.{j}.{name}.contractile_band{k}','respiratory','muscle',ring,.0018)
    return a
def as_primitives(atlas):
    # All outer surfaces first, all linings next, all lumens after. Internal
    # organs can intentionally overlap at junctions. Non-fluid actuators last.
    out=[]
    for p in atlas.items:
        n=p['name'];m=b.I[p['material']]
        if p['kind']=='ell':out.append(dict(name=n,kind='ell',mat=m,c=p['c'],r=p['r'],system=p['system']))
        else:
            for j,(x,y) in enumerate(zip(p['q'],p['q'][1:])):
                out.append(dict(name=n+f'.seg{j:03}',kind='tube',mat=m,a=x,b=y,r=p['r'],system=p['system']))
    rank=lambda p: 2 if '.lumen' in p['name'] else 1 if '.lining' in p['name'] else 3 if any(s in p['name'] for s in ('voice.fold','voice.tension','voice.tendon','voice.impact','mucosal_fold','valve_leaflet')) else 0
    return sorted(out,key=rank)
def configure():
    old.configure()
    if getattr(b,'v47',False):return b.atlas47
    a=make();b.P[:]=[p for p in b.P if not former(p['name'])]
    b.before47=list(b.P)
    from route47 import optimize
    a.routing=optimize(a,b.before47,b)
    detailed_tissues(a)
    b.P.extend(as_primitives(a));b.v47=True;b.atlas47=a
    # Reload both API references after mutation.
    old.engine=importlib.reload(old.engine)
    return a
if __name__=='__main__':
    a=configure();Path('organs47.json').write_text(json.dumps(dict(items=a.items,edges=a.edges,openings=a.openings,geometry=a.geometry,routing=a.routing),indent=2));print(len(a.items),len(a.edges),len(b.P))
