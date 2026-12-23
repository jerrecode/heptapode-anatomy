"""Live gas/blood coupling, recorded gut input and mechanical demand replay.
SI mol, J, Pa, m3 (blood compartment volumes in litres). Hypothetical coefficients.
"""
import argparse,json,math,os,tempfile
from pathlib import Path
import numpy as np
from physiology47 import ATM,P0,RT
from motor46 import lengths,FMAX
ROOT=Path(__file__).resolve().parent

def run(dt=.002,duration=18.,drive=1.,initial_o2=.004,exchange=True):
    if not all(map(math.isfinite,(dt,duration,drive,initial_o2))) or not 0<dt<=.005 or not 0<duration<=18 or not 0<=drive<=1 or initial_o2<0: raise ValueError('configuration')
    atlas=json.loads((ROOT/'organs47.json').read_text());g={x['id']:x for x in atlas['geometry']};pre=g['resp.0.in_bellows']['lumen_m3'];post=g['resp.0.out_bellows']['lumen_m3'];lung=sum(g[f'resp.0.air{k}']['lumen_m3'] for k in range(12))*.70
    v=np.tile([pre,lung,post],(7,1));gas=P0/RT*v[...,None]*ATM
    bv=np.array([4.,2.,3.]+[1.]*7);b=bv[:,None]*np.array([initial_o2,.005,.006]);initial=gas.sum((0,1))+np.array([b[:,0].sum(),b[:,1].sum(),0]);glucose0=b[:,2].sum();airin=np.zeros(3);airout=np.zeros(3);reaction=0.;nutrient=0.;water=0.;work=0.;heat=0.;requested=0.;uptake=0.;release=0.;err=0.;trace=[]
    gut=json.loads((ROOT/'physiology47_trace.json').read_text())['gut'];gt=[0]+[r['time_s'] for r in gut];gn=[0]+[r['nutrient_kg']/.180156 for r in gut];gw=[0]+[r['absorbed_water_kg'] for r in gut]
    motor=json.loads((ROOT/'trace46.json').read_text());mt=np.array([0]+[r['time_s'] for r in motor]);rates=[];old=lengths(np.zeros((7,7,3)))[0]
    for i,r in enumerate(motor):
        L=lengths(r['q'])[0];a=np.array(r['activation']);cap=np.array(r['capacity']);F=a*FMAX*cap[...,None,None];rates.append(np.maximum(F*(old-L),0).sum((1,2,3))/(mt[i+1]-mt[i]));old=L
    rates=np.array(rates);phase=np.arange(7)*2*np.pi/7;t=0.;i=0
    while t<duration-1e-12:
        h=min(dt,duration-t);t+=h;v[:,0]=pre*(1+.13*drive*np.cos(2*np.pi*t/4+phase));v[:,2]=post*(1-.13*drive*np.cos(2*np.pi*t/4+phase));p=gas.sum(-1)*RT/v
        dn=(np.maximum(P0-p[:,0],0)*1e-6*P0/RT*h)[:,None]*ATM;gas[:,0]+=dn;airin+=dn.sum(0)
        for a,z in [(0,1),(1,2)]:
            total=gas[:,a].sum(-1);f=np.minimum(np.maximum(p[:,a]-p[:,z],0)*.45e-6*P0/RT*h,total*.5);dn=gas[:,a]*(f/np.maximum(total,1e-30))[:,None];gas[:,a]-=dn;gas[:,z]+=dn
        if exchange:
            # Effective blood equilibrium fractions, not calibrated solubility or haemoglobin.
            frac=gas[:,1]/gas[:,1].sum(-1)[:,None];eq=np.array([.11,.055])*b[1,:2]/(bv[1]*np.array([.004,.005]));raw=h*.11*gas[:,1].sum(-1)[:,None]*(frac[:,:2]-eq)
            transfer=np.minimum(np.maximum(raw,-b[1,:2]/7),gas[:,1,:2]);gas[:,1,:2]-=transfer;b[1,:2]+=transfer.sum(0);uptake+=transfer[:,0].sum();release-=transfer[:,1].sum()
        total=gas[:,2].sum(-1);f=np.minimum(np.maximum(p[:,2]-P0,0)*1e-6*P0/RT*h,total*.5);dn=gas[:,2]*(f/np.maximum(total,1e-30))[:,None];gas[:,2]-=dn;airout+=dn.sum(0)
        new=float(np.interp(t,gt,gn));b[0,2]+=new-nutrient;nutrient=new;water=float(np.interp(t,gt,gw))
        q=.8*(1+.35*np.sin(2*np.pi*t));delta=np.zeros_like(b)
        for a,z,f in [(0,1,q),(1,2,q)]+[(2,j+3,q/7) for j in range(7)]+[(j+3,0,q/7) for j in range(7)]:
            dn=b[a]*h*f/bv[a];delta[a]-=dn;delta[z]+=dn
        b+=delta
        power=rates[min(len(rates)-1,np.searchsorted(mt[1:],t,side='left'))];demand=h*(power/.23+20)/2.8e6;actual=np.minimum(demand,np.minimum(b[3:,0]/6,b[3:,2]));b[3:,0]-=6*actual;b[3:,1]+=6*actual;b[3:,2]-=actual;reaction+=actual.sum();w=(power*h*actual/np.maximum(demand,1e-30)).sum();work+=w;requested+=power.sum()*h;heat+=actual.sum()*2.8e6-w
        residual=gas.sum((0,1))+np.array([b[:,0].sum(),b[:,1].sum(),0])+airout-airin-initial-np.array([-6,6,0])*reaction;err=max(err,float(abs(residual).max()),abs(b[:,2].sum()-glucose0-nutrient+reaction));assert min(gas.min(),b.min())>=-1e-12
        if i%max(1,round(.25/dt))==0 or t>=duration-1e-12:trace.append(dict(time_s=t,blood_o2_mol=float(b[:,0].sum()),blood_co2_mol=float(b[:,1].sum()),work_budget_J=float(work),requested_work_J=float(requested),oxygen_exchange_mol=float(uptake),co2_exchange_mol=float(release)))
        i+=1
    return dict(max_residual_mol=err,energy_residual_J=abs(work+heat-reaction*2.8e6),work_budget_J=work,requested_work_J=requested,oxygen_exchange_mol=uptake,co2_exchange_mol=release,absorbed_water_kg=water,metabolic_water_mol=6*reaction,trace=trace)

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',default='physiology49_report.json');a=p.parse_args();runs={k:run(**v) for k,v in {'nominal':{},'refined':{'dt':.001},'no_exchange':{'exchange':False},'zero_initial_oxygen_no_exchange':{'initial_o2':0,'exchange':False},'no_drive':{'drive':0}}.items()};assert all(r['max_residual_mol']<1e-10 and r['energy_residual_J']<1e-7 for r in runs.values());assert runs['zero_initial_oxygen_no_exchange']['work_budget_J']==0;assert runs['no_exchange']['oxygen_exchange_mol']==0;assert abs(runs['nominal']['work_budget_J']-runs['refined']['work_budget_J'])<.02*max(1,runs['refined']['work_budget_J']);out=Path(a.out);out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',dir=out.parent,delete=False) as f:json.dump(runs,f,indent=2);name=f.name;f.flush();os.fsync(f.fileno())
    os.replace(name,out);print({k:{n:float(v) for n,v in r.items() if n!='trace'} for k,r in runs.items()})
if __name__=='__main__':main()
