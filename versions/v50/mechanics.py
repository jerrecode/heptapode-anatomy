"""Reduced-order plantar load isolation; SI units. No geometry changes."""
import numpy as np, json, resource
from pressure import capacity

def contact(load, gap=.008, outer=.145, inner=.065, thickness=.025, modulus=2e6, core_k=1e5):
 if not (load>=0 and gap>=0 and outer>inner>0 and thickness>0 and modulus>0 and core_k>0): raise ValueError('invalid contact parameters')
 area=np.pi*(outer**2-inner**2); k=modulus*area/thickness
 d=load/k
 if d>gap:d=(load+core_k*gap)/(k+core_k)
 core=core_k*max(0,d-gap); ring=k*d
 return dict(load_N=load,compression_mm=d*1000,ring_N=ring,core_N=core,core_pressure_kPa=core/(np.pi*inner**2)/1000,ring_stress_kPa=ring/area/1000,force_error_N=load-ring-core)

def main():
 rows=[]
 for n in range(1,8):
  r=contact(10000*4.9/n);r['supporting_feet']=n;rows.append(r)
 for r in rows:assert abs(r['force_error_N'])<1e-8
 assert contact(0)['compression_mm']==0
 assert contact(100)['core_N']==0
 assert contact(49000)['core_N']>0
 try:contact(-1);raise AssertionError()
 except ValueError:pass
 report={'assumed_mass_kg':10000,'gravity':4.9,'foot_capacity_ml':capacity('radial0.foot.ink reservoir')*1e6,'cases':rows,'peak_rss_mib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024}
 with open('mechanics_report.json','w') as f:json.dump(report,f,indent=2)
 print(json.dumps(report,indent=2))
if __name__=='__main__':main()
