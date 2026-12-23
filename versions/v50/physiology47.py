"""Separated conservative physiology stages. Geometry-derived capacities,
hypothetical transport coefficients. No empirical metabolic calibration."""
from pathlib import Path
import numpy as np, json, math, time, resource
from dataclasses import dataclass
def load():return json.loads(Path('organs47.json').read_text())
def geometry(atlas):return {x['id']:x for x in atlas['geometry']}
def gut_run(dt=.10,duration=360.,meal_scale=1.):
    if dt<=0 or duration<=0 or not 0<=meal_scale<=20:raise ValueError('positive duration and step, bounded meal scale')
    g=geometry(load());names=['esophagus','crop','stomach','pylorus','caecum']+[f'intestine{i+1}' for i in range(12)]+['rectum']
    cap=np.array([g['gut.'+n]['lumen_m3']*1000 if not n.startswith('intestine') else g['gut.intestine']['lumen_m3']*1000/12 for n in names])
    # kg [water, convertible food substrate, dissolved nutrient, indigestible].
    x=np.zeros((len(names),4));x[0]=meal_scale*np.array([.32,.16,.025,.055]);initial=x.sum()
    water_pool=0.8;initial+=water_pool
    absorbed=np.zeros(4);waste=np.zeros(4);secreted=0.;trace=[];max_res=0.;t=0.;peak_fill=float(np.max(x.sum(axis=1)/cap))
    transit=np.array([1.7,30,75,3,33]+[8]*12+[20.])
    # Hydrolysis and absorption rates, illustrative rather than scaled anatomy-specific.
    kdig=np.array([0,0,.013,0,.025]+[.018]*12+[0.])
    kw=np.array([0,0,0,0,.003]+[.004]*12+[.02])
    kn=np.array([0,0,0,0,.01]+[.022]*12+[.002])
    stride=max(1,int(round(2/dt)))
    for i in range(int(np.ceil(duration/dt))):
        h=min(dt,duration-t)
        # Withdraw liquid secretions from a finite separate internal pool.
        add=min(water_pool,h*.0012*(1 if t<180 else 0),max(0,cap[2]-x[2].sum()))
        x[2,0]+=add;water_pool-=add;secreted+=add
        convert=x[:,1]*(-np.expm1(-kdig*h));x[:,1]-=convert;x[:,2]+=convert
        water=x[:,0]*(-np.expm1(-kw*h));nutr=x[:,2]*(-np.expm1(-kn*h))
        x[:,0]-=water;x[:,2]-=nutr;absorbed[0]+=water.sum();absorbed[2]+=nutr.sum()
        # Explicit finite-volume advection, simultaneous outflows; downstream
        # fill limit reserved using the pre-transfer receiver capacity.
        wave=.65+.35*np.sin(2*np.pi*t/6-np.arange(len(x))*.67)
        frac=-np.expm1(-h*wave/transit)
        flow=x*frac[:,None];mass=flow.sum(axis=1)
        available=np.maximum(0,cap[1:]-x[1:].sum(axis=1))
        flow[:-1]*=np.minimum(1,available/np.maximum(mass[:-1],1e-30))[:,None]
        x-=flow;x[1:]+=flow[:-1];waste+=flow[-1];t+=h
        res=abs(x.sum()+water_pool+absorbed.sum()+waste.sum()-initial);max_res=max(max_res,res)
        peak_fill=max(peak_fill,float(np.max(x.sum(axis=1)/cap)))
        assert np.min(x)>=-1e-12 and water_pool>=-1e-12 and peak_fill<=1+1e-10
        if i%stride==0 or i==int(np.ceil(duration/dt))-1:
            trace.append(dict(time_s=t,contents_kg=x.sum(axis=1).tolist(),nutrient_kg=float(absorbed[2]),absorbed_water_kg=float(absorbed[0]),waste_kg=float(waste.sum())))
    return dict(names=names,capacity_kg=cap.tolist(),initial_mass_kg=initial,contents_kg=x.tolist(),remaining_secretion_water_kg=water_pool,secreted_water_kg=secreted,absorbed_kg=absorbed.tolist(),excreted_kg=waste.tolist(),max_mass_residual_kg=max_res,max_fill_fraction=peak_fill,trace=trace,dt_s=dt)
P0=101325.;RT=8.314462618*310.;ATM=np.array([.2095,.0004,.7901])
def respiration_run(dt=.001,duration=18.,drive=1.,voice=True):
    if dt<=0 or dt>.005 or duration<=0 or not 0<=drive<=1:raise ValueError('time and drive')
    g=geometry(load()); # geometry-derived gas volume and explicit 3 cells per territory
    pre=g['resp.0.in_bellows']['lumen_m3'];post=g['resp.0.out_bellows']['lumen_m3']
    lung=sum(g[f'resp.0.air{k}']['lumen_m3'] for k in range(12))*.70 # remove estimated duplicated manifolds; not exact union
    v0=np.tile([pre,lung,post],(7,1));vol=v0.copy();n=P0/RT*vol[...,None]*ATM
    initial=n.sum(axis=(0,1));inlet=np.zeros(3);exhaust=np.zeros(3);voiced=np.zeros(3);to_blood=np.zeros(3);max_res=0.;trace=[];t=0.;max_pressure=0.;peak_q=0.
    phases=np.arange(7)*2*np.pi/7
    stride=max(1,int(round(.02/dt)))
    for i in range(int(np.ceil(duration/dt))):
        h=min(dt,duration-t);tm=t+h
        phase=2*np.pi*tm/4+phases
        # Antiphase independent active bellows: driving the pre-sac while
        # expanding post-sac creates positive unidirectional pressure head.
        vol[:,0]=pre*(1+.13*drive*np.cos(phase));vol[:,2]=post*(1-.13*drive*np.cos(phase))
        p=n.sum(axis=-1)*RT/vol
        # Linearized one-way pressure conductance, molar flow. Transfer is
        # capped by available donor gas; source fractions carried exactly.
        f0=np.maximum(P0-p[:,0],0)*1.0e-6*P0/RT*h
        dn=f0[:,None]*ATM;n[:,0]+=dn;inlet+=dn.sum(axis=0)
        flow=np.maximum(p[:,0]-p[:,1],0)*.45e-6*P0/RT*h
        def transfer(i,j,q):
            total=n[:,i].sum(axis=-1);f=np.minimum(q,total*.5)
            mass=n[:,i]*(f/np.maximum(total,1e-30))[:,None];n[:,i]-=mass;n[:,j]+=mass
            return f
        q01=transfer(0,1,flow)
        flow=np.maximum(p[:,1]-p[:,2],0)*.45e-6*P0/RT*h
        q12=transfer(1,2,flow)
        # Exchange against assumed mixed-venous equivalent fractions.
        # Net O2 leaves gas; CO2 enters from body reservoir. Stoichiometric
        # model with independent explicit conservation ledgers.
        mol=n[:,1].sum(axis=-1)
        sink=np.minimum(n[:,1,0],h*.11*mol*np.maximum(n[:,1,0]/np.maximum(mol,1e-30)-.11,0))
        source=sink*.8;n[:,1,0]-=sink;n[:,1,1]+=source
        to_blood[0]+=sink.sum();to_blood[1]-=source.sum()
        # Vocal mode allows part of exhalation through a pressure-fed common
        # header; fraction follows a gated control envelope (not resolved CFD).
        gate=(.30+.24*np.sin(2*np.pi*tm*.8)**2) if voice and 5<=tm<=14 else 0.
        f=np.maximum(p[:,2]-P0,0)*1.0e-6*P0/RT*h
        total=n[:,2].sum(axis=-1);f=np.minimum(f,total*.5)
        mass=n[:,2]*(f/np.maximum(total,1e-30))[:,None];n[:,2]-=mass
        exhaust+=(1-gate)*mass.sum(axis=0);voiced+=gate*mass.sum(axis=0)
        max_res=max(max_res,float(np.max(abs(n.sum(axis=(0,1))+exhaust+voiced+to_blood-initial-inlet))))
        max_pressure=max(max_pressure,float(np.max(abs(p-P0))))
        peak_q=max(peak_q,float(np.sum(q12)/h*RT/P0));t=tm
        assert np.min(n)>=-1e-12
        if i%stride==0 or i==int(np.ceil(duration/dt))-1:
            trace.append(dict(time_s=t,pre_bellows_L=float(vol[:,0].sum()*1000),post_bellows_L=float(vol[:,2].sum()*1000),lung_flow_L_s=float(q12.sum()/h*RT/P0*1000),voice_flow_L_s=float(f.sum()*gate/h*RT/P0*1000),mean_pre_gauge_Pa=float(np.mean(p[:,0]-P0)),mean_post_gauge_Pa=float(np.mean(p[:,2]-P0)),oxygen_uptake_mmol=float(to_blood[0]*1000),lung_O2_fraction=float(n[:,1,0].sum()/n[:,1].sum())))
    return dict(pre_bellows_nominal_L=pre*1000,post_bellows_nominal_L=post*1000,exchange_gas_volume_L=lung*1000,oxygen_uptake_mol=float(to_blood[0]),co2_release_mol=float(-to_blood[1]),ambient_inlet_mol=inlet.tolist(),ambient_exhaust_mol=exhaust.tolist(),voice_exhaust_mol=voiced.tolist(),max_species_balance_residual_mol=max_res,max_absolute_gauge_Pa=max_pressure,peak_exchange_L_s=peak_q*1000,trace=trace,dt_s=dt)
def main():
    start=time.perf_counter();G=gut_run();R=respiration_run()
    # independent step refinements and zero-drive boundary (gas chemistry
    # disabled only in comparison? zero-drive still exchange induces flow).
    G2=gut_run(.05);R2=respiration_run(.0005)
    empty=gut_run(.1,60,meal_scale=0);full=gut_run(.1,360,meal_scale=12)
    no_voice=respiration_run(.001,8,voice=False);no_drive=respiration_run(.001,8,drive=0,voice=False)
    assert empty['absorbed_kg'][2]==0 and full['max_fill_fraction']<=1 and no_voice['voice_exhaust_mol']==[0.,0.,0.]
    assert max(empty['max_mass_residual_kg'],full['max_mass_residual_kg'])<1e-9 and no_drive['max_species_balance_residual_mol']<1e-9
    assert G['max_mass_residual_kg']<1e-9 and G2['max_mass_residual_kg']<1e-9
    assert R['max_species_balance_residual_mol']<1e-8 and R2['max_species_balance_residual_mol']<1e-8
    report=dict(gut={k:v for k,v in G.items() if k!='trace'},respiratory={k:v for k,v in R.items() if k!='trace'},refinement=dict(gut_absorption_delta_kg=abs(G['absorbed_kg'][2]-G2['absorbed_kg'][2]),gut_waste_delta_kg=abs(sum(G['excreted_kg'])-sum(G2['excreted_kg'])),respiratory_O2_delta_mol=abs(R['oxygen_uptake_mol']-R2['oxygen_uptake_mol']),respiratory_voice_exhaust_delta_mol=float(np.max(abs(np.array(R['voice_exhaust_mol'])-R2['voice_exhaust_mol'])))),boundary_tests=dict(zero_food_nutrient_absorbed_kg=empty['absorbed_kg'][2],large_meal_peak_fill=full['max_fill_fraction'],large_meal_mass_residual_kg=full['max_mass_residual_kg'],voice_disabled_exhaust_mol=no_voice['voice_exhaust_mol'],zero_mechanical_drive_flow_L_s=no_drive['peak_exchange_L_s']),elapsed_s=time.perf_counter()-start,peak_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,scope='Lumped active bellows; no empirical gas exchange capacity, no whole-body blood oxygen coupling; illustrative digestion kinetics and directed flow, no deforming intestine mechanics')
    Path('physiology47_report.json').write_text(json.dumps(report,indent=2));Path('physiology47_trace.json').write_text(json.dumps(dict(gut=G['trace'],respiratory=R['trace']),separators=(',',':')));print(json.dumps(report,indent=2))
if __name__=='__main__':main()
