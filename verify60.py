from cycle60 import *
import tempfile,resource
a=R['audit']
pairs=[r for k in ('vessel_fixed','vessel_vessel') for r in a[k]['list']]
gate=sum(a[k]['pairs_overlapping'] for k in ('vessel_fixed','vessel_vessel'))<=3 and all(x[2]>-.015 for x in pairs)
tr={k:run(k) for k in ('fed','quiet','fasted','no_exchange','no_pump','depleted','anoxia')}
tr['refined']=run('fed',.01)
for k,v in tr.items():
    r=v[-1];print(k,round(r['work_J'],3),round(r['voice_mmol'],2),round(r['blood_O2_mmol'],3))
    assert r['error_mmol']<1e-6 and max(j['energy_error_J'] for j in v)<1e-6
assert tr['anoxia'][-1]['work_J']==tr['fasted'][-1]['uptake_mmol']==tr['quiet'][-1]['voice_mmol']==0
assert 0<tr['depleted'][-1]['work_J']<tr['fed'][-1]['work_J']
assert tr['fed'][-1]['uptake_mmol']>0 and tr['quiet'][-1]['bypass_mmol']>0
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'state.json'
    x=new();y=new()
    for i in range(100):
        advance(x);advance(y);save(y,p);y=load(p)
    assert all(np.array_equal(x[k],y[k]) for k in x)
    size=p.stat().st_size
diff={k:abs(v-tr['refined'][-1][k])/max(abs(v),1e-12) for k,v in tr['fed'][-1].items() if k not in ('error_mmol','energy_error_J')}
assert diff['work_J']<.02
save(dict(traces=tr,relative_change=diff,checkpoint_bytes=size,restart_equal=True,peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,geometry_pass=gate,overlaps=pairs),root/'results60.json')
print(size,diff['work_J'])
