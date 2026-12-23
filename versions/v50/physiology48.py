"""Experimental conservative glucose-equivalent systemic transport replay.
V47 gas/gut traces are one-way boundary inputs, not bidirectional coupling.
All parameters are hypothetical; SI amounts in mol, energy in J, volume in L.
"""
import json, math, argparse, os, tempfile
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent

def simulate(gut,resp,dt=.05,duration=18.,activity=1.,oxygen=True):
    if not all(map(math.isfinite,(dt,duration,activity))) or not 0<dt<=.1 or not 0<duration<=18 or not 0<=activity<=10: raise ValueError('invalid integration configuration')
    # Central venous, pulmonary, arterial, seven regional tissue blood pools.
    vol=np.array([4.,2.,3.]+[1.]*7); x=vol[:,None]*np.array([.004,.005,.006]); initial=x.sum(axis=0).copy()
    initial_water=water=0.; inputs=np.zeros(3); outputs=np.zeros(3); reacted=0.; work=heat=0.; trace=[]; maxerr=0.; fatigue=np.zeros(7)
    gt=np.array([0.]+[r['time_s'] for r in gut]); rt=np.array([0.]+[r['time_s'] for r in resp]); gn=np.array([0.]+[r['nutrient_kg'] for r in gut]); gw=np.array([0.]+[r['absorbed_water_kg'] for r in gut]); ro=np.array([0.]+[r['oxygen_uptake_mmol']/1000 for r in resp]); prev=np.zeros(3)
    t=0.; i=0
    while t<duration-1e-12:
        h=min(dt,duration-t); t+=h
        cumulative=np.array([np.interp(t,rt,ro) if oxygen else 0.,np.interp(t,gt,gn)/.180156,np.interp(t,gt,gw)])
        inc=cumulative-prev; prev=cumulative; x[1,0]+=inc[0]; x[0,2]+=inc[1]; water+=inc[2]; inputs+=np.array([inc[0],0,inc[1]])
        # Equal flow around closed loop, with pulsatile regional redistribution.
        phase=2*np.pi*t; weights=1/(1+.5*activity*(.5+.5*np.sin(phase+np.arange(7)*2*np.pi/7))); weights/=weights.sum(); q=.8*(1+.35*np.sin(phase)); edges=[(0,1,q),(1,2,q)]+[(2,j+3,q*w) for j,w in enumerate(weights)]+[(j+3,0,q*w) for j,w in enumerate(weights)]
        delta=np.zeros_like(x)
        for a,b,f in edges:
            moved=x[a]*(h*f/vol[a]); delta[a]-=moved;delta[b]+=moved
        x+=delta
        # CO2 release is bounded by actual blood inventory; V47 exhaust is not updated.
        co2=min(x[1,1],h*.00045*x[1,1]/.01); x[1,1]-=co2;outputs[1]+=co2
        demand=h*(.000008+.000025*activity*(.5+.5*np.sin(phase+np.arange(7)*2*np.pi/7)))
        r=np.minimum(demand,np.minimum(x[3:,0]/6,x[3:,2])); x[3:,0]-=6*r;x[3:,2]-=r;x[3:,1]+=6*r
        reacted+=r.sum(); energy=r.sum()*2.8e6; work+=.23*energy;heat+=.77*energy; fatigue=np.clip(fatigue+h*(.15*(1-r/np.maximum(demand,1e-30))-.025*fatigue),0,1)
        residual=x.sum(axis=0)-initial-inputs+outputs-np.array([-6,6,-1])*reacted; maxerr=max(maxerr,float(abs(residual).max())); assert x.min()>=-1e-12
        if i%max(1,round(.25/dt))==0 or t>=duration-1e-12:trace.append(dict(time_s=t,oxygen_mol=float(x[:,0].sum()),glucose_mol=float(x[:,2].sum()),co2_mol=float(x[:,1].sum()),work_J=float(work),heat_J=float(heat),fatigue=fatigue.tolist(),demand_fraction=float(r.sum()/demand.sum())))
        i+=1
    return dict(max_species_residual_mol=maxerr,energy_residual_J=float(abs(work+heat-reacted*2.8e6)),absorbed_water_kg=float(water),reacted_glucose_mol=float(reacted),metabolic_water_mol=float(6*reacted),work_J=float(work),heat_J=float(heat),final_blood_mol=x.tolist(),trace=trace)

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',default='physiology48_report.json');a=p.parse_args(); data=json.loads((ROOT/'physiology47_trace.json').read_text());g,r=data['gut'],data['respiratory']; runs={k:simulate(g,r,**v) for k,v in {'nominal':{},'refined':{'dt':.025},'no_oxygen_input':{'oxygen':False},'exercise':{'activity':10},'rest':{'activity':0}}.items()};
    for v in runs.values():assert v['max_species_residual_mol']<1e-10 and v['energy_residual_J']<1e-7
    assert abs(runs['nominal']['work_J']-runs['refined']['work_J'])/runs['refined']['work_J']<.02
    out=Path(a.out);out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',dir=out.parent,delete=False) as f:json.dump(runs,f,indent=2);name=f.name;f.flush();os.fsync(f.fileno())
    os.replace(name,out)
    print({k:{n:v[n] for n in ('max_species_residual_mol','energy_residual_J','work_J')} for k,v in runs.items()})
if __name__=='__main__':main()
