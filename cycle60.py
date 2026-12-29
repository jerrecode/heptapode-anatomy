"""Reduced V59 physiology. SI except L, mmol, kPa and seconds. Sequential restartable stages."""
import json, math, argparse, os
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
R=json.loads((root/'versions/v59/report59.json').read_text())
D=R['physiology']['demand']
def volume(name):
    x=R['organs'][name]
    return x.get('lumen_L',x['mesh_L'])
V=np.array([[volume(f'{k} {j}') for k in ('intake sac','lung','exhaust sac')] for j in range(1,8)])
V[:,1]*=.45
BV=D['blood_L']*np.array([.34,.12,.19]+[.05]*7)
air=np.array([.21,.0004,.7896])
P=101.325
RT=2.48 # kPa L per mmol
phase=np.arange(7)*2*np.pi/7
def volumes(t,drive):
    v=V.copy()
    d=.06*drive*np.sin(phase+t*2*np.pi/7)
    v[:,0]*=1+d
    v[:,2]*=1-d
    return v
def inventory(s):
    b=s['blood'].sum(0)
    return (s['gas'].sum((0,1))+s['chest']+s['net_out']+
            [b[0]+6*s['ox'],b[1]-6*s['ox'],0]).tolist()+[b[2]+s['gut'].sum()+s['waste']+s['ox']]
def new(case='fed',dt=.02):
    if case not in ('fed','fasted','depleted','anoxia','quiet','no_exchange','no_pump') or dt not in (.01,.02):raise ValueError('case or step')
    gut=np.zeros(16)
    if case!='fasted':gut[[0,1,2,3]]=[500,250,100,35]
    s=dict(case=case,dt=dt,i=0,next=0,blood=BV[:,None]*[0 if case=='anoxia' else .4 if case=='depleted' else 7.,20.,5.],
           gas=volumes(0,case!='no_pump')[...,None]*air*P/RT,chest=air*volume('voice chest')*P/RT,
           net_out=np.zeros(3),gut=gut,waste=0.,absorbed=0.,ox=0.,heat=0.,work=0.,voice=0.,bypass=0.,
           area=np.ones(7),fatigue=np.zeros(7),q=np.zeros((7,7,3)),residual=0.,pressure=0.,
           lag=np.zeros((round(R['physiology']['nerve']['local_loop_ms']/1000/dt),7,7)),pad=np.zeros((7,7)),ink=np.zeros(7))
    s['initial']=np.array(inventory(s))
    return s
def breathe(s,h,t):
    for i in range(5):gas_step(s,h/5,t-h+(i+1)*h/5)
def gas_step(s,h,t):
    g=s['gas']; chest=s['chest']; b=s['blood']
    p=g.sum(2)*RT/volumes(t,s['case']!='no_pump')
    pc=chest.sum()*RT/volume('voice chest')
    # linearized resistive check valves. Bound outgoing flow by donor stock.
    def flux(x,dp,k):
        return x*np.minimum(.3,h*k*np.maximum(dp,0)*P/RT/x.sum(1))[:,None]
    intake=h*1.6*np.maximum(P-p[:,0],0)[:,None]*air*P/RT
    g[:,0]+=intake;s['net_out']-=intake.sum(0)
    for j in (0,1):
        m=flux(g[:,j],p[:,j]-p[:,j+1],1.2)
        g[:,j]-=m;g[:,j+1]+=m
    m=flux(g[:,2],p[:,2]-pc,1.3)
    chest+=m.sum(0);g[:,2]-=m
    dp=max(0.,chest.sum()*RT/volume('voice chest')-P)
    voice=3*max(0.,dp-.35) if s['case']!='quiet' and 4<t%18<14 else 0
    bypass=(.25 if voice else 4)*dp+9*max(0.,dp-1.6)
    out=chest*min(.4,(voice+bypass)*h*P/RT/chest.sum())
    chest-=out;s['net_out']+=out;s['pressure']=dp
    part=out.sum()*voice/max(voice+bypass,1e-20)
    s['voice']+=part;s['bypass']+=out.sum()-part
    if s['case'] not in ('anoxia','depleted','no_exchange'):
        frac=g[:,1,:2]/g[:,1].sum(1)[:,None]
        eq=b[1,:2]/BV[1]*[.018,.003]
        m=np.clip(h*V[:,1,None]*2*(frac-eq),-b[1,:2]/7,g[:,1,:2])
        g[:,1,:2]-=m;b[1,:2]+=m.sum(0)
def digest(s,h,t):
    x=s['gut'];b=s['blood']
    # crop, stomach, 12 intestinal cells, hindgut, exit. Glucose equivalents only.
    rate=np.array([1/300,1/900]+[12/(R['physiology']['gut']['residence_h']*3600)]*12+[1/600,1/60])
    m=x*(-np.expm1(-rate*h*(1+.35*np.sin(t-np.arange(16)))))
    x-=m;x[1:]+=m[:-1];s['waste']+=m[-1]
    a=x[2:14]*(-np.expm1(-.003*h/(1+b[0,2]/BV[0]/5)))
    x[2:14]-=a;b[0,2]+=a.sum();s['absorbed']+=a.sum()
def circulate(s,h,t):
    b=s['blood']; weights=s['area']**2;weights/=weights.sum()
    q=(D['co_rest_L_s']+.55*(D['co_max_L_s']-D['co_rest_L_s']))*(1+.45*np.sin(2*np.pi*t*D['hr_max']/60))
    out=b*(q*h*np.r_[1.,1.,1.,weights]/BV)[:,None]
    b-=out;b[0]+=out[3:].sum(0);b[1:3]+=out[:2];b[3:]+=weights[:,None]*out[2]
def actuate(s,h,t):
    b=s['blood'];q=s['q'];lag=s['lag'];idx=s['i']%len(lag)
    theta=phase[:,None]+phase[None,:]*.23
    terrain=.63+.12*np.sin(theta*3)
    target=np.clip(.54+.43*np.sin(2*t+theta)-.25*lag[idx],0,1)
    # Three opposed tendon pairs per digit. Overdamped coordinates, bounded shortening.
    error=target[...,None]*np.array([1,.8,.55])-q
    act=np.stack((np.maximum(error,0),np.maximum(-error,0)),axis=-1)
    stress=(act[...,0]-act[...,1])*3800*(1-s['fatigue'][:,None,None])
    passive=260*q+1250*s['pad'][...,None]
    chem=np.minimum(b[:,0]/6,b[:,2])*2700
    base=np.minimum(chem,D['rest_W']*h*BV/BV.sum())
    cap=(chem[3:]-base[3:])*.23
    gain=np.ones(7)
    for j in range(24):
        force=stress*gain[:,None,None]
        dq=np.clip(q+h*(force-passive)/650,0,1)-q
        work=np.maximum(0,force*dq*.08).sum((1,2))
        over=work>cap
        if not over.any():break
        gain[over]*=.5 if j<21 else 0
    else:raise ArithmeticError('energy constraint')
    q+=dq
    used=base.copy();used[3:]+=work/.23
    reaction=used/2700
    b+=reaction[:,None]*[-6,6,-1]
    s['ox']+=reaction.sum();s['work']+=work.sum();s['heat']+=used.sum()-work.sum()
    s['fatigue'][:]=np.clip(s['fatigue']*math.exp(-h/12)+work/9000,0,.9)
    s['pad']+=(np.maximum(0,q[:,:,0]-terrain)-s['pad'])*(-math.expm1(-h/.095))
    lag[idx]=s['pad']
    pressure=s['pad'].mean(1)*75
    s['area']+=(1/(1+pressure/9)-s['area'])*(-math.expm1(-h/.12))
    s['ink']+=(pressure*.055-s['ink'])*(-math.expm1(-h/.3))
stages=[breathe,digest,circulate,actuate]
def advance(s):
    h=s['dt'];j=s['next'];stages[j](s,h,(s['i']+1)*h)
    s['next']=(j+1)%4;s['i']+=int(j==3)
    err=max(abs(np.array(inventory(s))-s['initial']))
    s['residual']=max(s['residual'],err)
    if not err<1e-6 or not all(np.isfinite(s[k]).all() and s[k].min()>=-1e-9 for k in ['gas','chest','blood','gut','q']):raise ArithmeticError('inventory')
def save(s,path):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(s,default=lambda v:v.tolist(),allow_nan=False))
    os.replace(tmp,path)
def load(path):
    return {k:np.array(v) if isinstance(v,list) else v for k,v in json.loads(path.read_text()).items()}
def row(s):
    return dict(seconds=s['i']*s['dt'],work_J=s['work'],blood_O2_mmol=s['blood'][:,0].sum(),uptake_mmol=s['absorbed'],chamber_kPa=s['pressure'],voice_mmol=s['voice'],bypass_mmol=s['bypass'],digit_mean=s['q'][:,:,0].mean(),pad=s['pad'].max(),ink_kPa=s['ink'].max(),min_area=s['area'].min(),energy_error_J=abs(s['work']+s['heat']-s['ox']*2700),error_mmol=s['residual'])
def run(case,dt=.02,duration=18):
    s=new(case,dt);rows=[row(s)]
    for i in range(round(duration/dt)):
        for _ in stages:advance(s)
        if s['i']%round(.2/dt)==0:rows.append(row(s))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['init','next','cycle']+[f.__name__ for f in stages])
    p.add_argument('--file',type=Path,default=Path('state60.json'))
    p.add_argument('--case',default='fed')
    a=p.parse_args()
    if a.stage=='init':s=new(a.case)
    else:
        s=load(a.file)
        if a.stage not in ('next','cycle',stages[s['next']].__name__):p.error('expected '+stages[s['next']].__name__)
        for _ in range(4 if a.stage=='cycle' else 1):advance(s)
    save(s,a.file);print(row(s),stages[s['next']].__name__)
