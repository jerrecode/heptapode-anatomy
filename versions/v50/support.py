"""Static rigid trunk on seven unilateral nonlinear plantar supports. SI units."""
import numpy as np, json, resource, time
import plantar as p
XY=np.array(p.h.f.centers)[:,:2]
B=np.column_stack((np.ones(7),XY))
def solve(mass=10000.,gravity=4.9,com=(0.,0.),enabled=None,terrain=None):
    enabled=np.ones(7,bool) if enabled is None else np.asarray(enabled,bool)
    terrain=np.zeros(7) if terrain is None else np.asarray(terrain,float)
    com=np.asarray(com,float)
    if enabled.shape!=(7,) or terrain.shape!=(7,) or com.shape!=(2,) or not np.isfinite(np.r_[mass,gravity,com,terrain]).all() or mass<=0 or gravity<=0: raise ValueError('invalid inputs')
    A=B[enabled]; h=terrain[enabled]; target=mass*gravity*np.r_[1.,com]
    if np.linalg.matrix_rank(A)<3: raise ValueError('insufficient noncollinear supports')
    q=np.array([.003,0.,0.]); k=p.AREA*p.E/p.H
    def evaluate(q):
        d=np.maximum(A@q+h,0); f=k*d*(1+2*(d/p.H)**2)+p.CORE*np.maximum(d-p.GAP,0)
        tangent=(k*(1+6*(d/p.H)**2)+p.CORE*(d>p.GAP))*(A@q+h>0)
        energy=np.sum(k*(d*d/2+d**4/(2*p.H**2))+p.CORE*np.maximum(d-p.GAP,0)**2/2)-target@q
        return d,f,tangent,energy
    for it in range(100):
        d,f,t,e=evaluate(q); residual=A.T@f-target
        if np.max(abs(residual))<1e-4:break
        J=A.T@(t[:,None]*A)
        step=np.linalg.lstsq(J+np.eye(3)*1e-5,-residual,rcond=None)[0]
        alpha=1.
        for _ in range(60):
            trial=q+alpha*step
            if evaluate(trial)[3]<=e+1e-4*alpha*(residual@step):break
            alpha*=.5
        q=trial
        if np.linalg.norm(q)>1:raise ValueError('no supported equilibrium')
    else:raise ValueError('equilibrium did not converge')
    if max(d)>.8*p.H:raise ValueError('pad strain exceeds model domain')
    loads=np.zeros(7);loads[enabled]=f; compression=np.zeros(7);compression[enabled]=d
    return dict(loads_N=loads.tolist(),compression_mm=(compression*1000).tolist(),core_N=(p.CORE*np.maximum(compression-p.GAP,0)).tolist(),residual_N_Nm=residual.tolist(),pose=q.tolist(),iterations=it+1)
def main():
    start=time.perf_counter(); cases={}
    for name,kw in [('centered',{}),('offset',dict(com=(.7,.3))),('one_raised',dict(enabled=[0,1,1,1,1,1,1])),('uneven',dict(terrain=[.002,0,0,-.001,0,0,0]))]:
        r=solve(**kw);assert max(abs(np.array(r['residual_N_Nm'])))<1e-4;assert min(r['loads_N'])>=0;cases[name]=r
    assert np.ptp(cases['centered']['loads_N'])<1e-4
    assert cases['one_raised']['loads_N'][0]==0
    for kw in [dict(mass=-1),dict(enabled=[1,0,0,0,0,0,0]),dict(com=(10,0))]:
        try:solve(**kw)
        except ValueError:pass
        else:raise AssertionError('invalid case accepted')
    report=dict(cases=cases,seconds=time.perf_counter()-start,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    json.dump(report,open('support_report.json','w'),indent=2);print(json.dumps(report,indent=2))
if __name__=='__main__':main()
