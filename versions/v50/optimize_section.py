"""Similarity scaling of explicit section, retaining relative geometry."""
import section_design as s
import math,json,time

def main():
    start=time.perf_counter(); cases=[]
    for load in [7000,11135.25]:
     a=s.audit(load); scale=(a['design_moment_Nm']/a['combined_capacity_Nm'])**(1/3)
     cases.append(dict(load_N=load,minimum_diameter_m=2*s.R*scale,scale=scale,capacity_Nm=a['combined_capacity_Nm']*scale**3,bone_stress_MPa=a['bone_nominal_stress_MPa']))
     assert math.isclose(cases[-1]['capacity_Nm'],a['design_moment_Nm'])
    json.dump(cases,open('scaling_report.json','w'),indent=2);print(cases)

if __name__=="__main__":main()
