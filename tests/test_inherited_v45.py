"""Regression, numerical oracle and physical-domain checks for V45."""
import numpy as np,time
import unittest
from heptapod.physiology.vascular45 import solve_foot, digit_shape, geometric_audit, routes
from heptapod.anatomy.foot43 import Control
from heptapod.physiology.physiology45 import State
from heptapod.anatomy import hub45 as h
def full_oracle(sol,head=13000.,venous=4000.,j=0):
    # Independent full 28-node model, no Schur reduction. 14 ring nodes and
    # 14 digit inlet/outlet nodes, each upstream branch independently stamped.
    M=np.zeros((28,28));rhs=np.zeros(28)
    def edge(i,k,r):
        g=1/r;M[i,i]+=g;M[k,k]+=g;M[i,k]-=g;M[k,i]-=g
    for kind in (0,1):
        o=7*kind;g=1/sol['feed_R'][kind]
        M[o+j,o+j]+=g;rhs[o+j]+=g*(venous+head if kind==0 else venous)
        for k in range(7):
            edge(o+k,o+(k+1)%7,sol['ring_R'][kind,k])
            edge(o+k,14+o+k,sol['branch_R'][kind,k]/sol['branch_area'][kind,k]**2)
    for k in range(7):edge(14+k,21+k,sol['digit_R'][k])
    p=np.linalg.solve(M,rhs)
    return float(np.max(abs(p[:14]-sol['ring_Pa'].ravel()))),float(np.max(abs(p[14:]-sol['root_Pa'].ravel())))
def run():
    t=time.perf_counter();rng=np.random.default_rng(451)
    stats=dict(cases=0,max_KCL_m3_s=0.,max_oracle_error_Pa=0.,max_iter=0,port_checks=0,max_port_gap_m=0.)
    for i in range(24):
        cs=[Control(float(rng.uniform()),float(rng.uniform(.7,1.4)),float(rng.uniform(.75,1.3))) for j in range(7)]
        a=rng.uniform(0,1,7);j=i%7
        sol=solve_foot(cs,a,j=j,external=float(rng.uniform(0,14000)),blocked_ring=(i%2,(i//2)%7) if i%3==0 else None)
        assert np.min(sol['flow'])>=0 and sol['kcl']<1e-12
        er=full_oracle(sol,j=j);stats['max_oracle_error_Pa']=max(stats['max_oracle_error_Pa'],*er)
        assert max(er)<1e-6
        for k in range(2):
            for m in range(7):
                gap=float(np.linalg.norm(sol['paths'][k]['branches'][m][-1]-sol['paths'][k]['axial'][m][0]));stats['max_port_gap_m']=max(stats['max_port_gap_m'],gap);stats['port_checks']+=1
                assert gap<1e-12
        stats['cases']+=1;stats['max_KCL_m3_s']=max(stats['max_KCL_m3_s'],sol['kcl']);stats['max_iter']=max(stats['max_iter'],sol['iterations'])
    u=[Control(0,1,1)]*7;a=np.zeros(7)
    normal=solve_foot(u,a);zero=solve_foot(u,a,head=0)
    assert abs(zero['flow']).max()<1e-14
    occluded=solve_foot(u,a,blocked_ring=(0,0));assert np.min(occluded['branch_flow'])>0
    compressed=solve_foot(u,a,external=15000);assert compressed['flow'].sum()<normal['flow'].sum()
    assert np.min(compressed['branch_area'])<np.min(normal['branch_area'])
    for c in [Control(0,1,1),Control(.5,.7,.75),Control(1,1.4,1.3)]:
        for x in digit_shape(c):assert np.isfinite(x[0]).all() and (x[0]>0).all()
    # Additional deterministic extremes, distinct from tuning and heldout random.
    ex=[]
    for c in (.035,.18,.38,.62,.88):
        for st,fl in ((.72,1.27),(1.38,.77)):
            cs=[Control(c,st,fl)]*7
            r=geometric_audit(routes(0,cs),hub_fn=h.material)
            ex.append({k:r[k] for k in ('samples','rigid','ink','outside_legacy_hub','cross_network')})
    stats['additional_geometry']={k:sum(r[k] for r in ex) for k in ex[0]}
    stats['additional_poses']=len(ex)
    allfeet=[]
    for j in range(7):
        audit=geometric_audit(routes(j,[Control(.45,1.08,.91)]*7),hub_fn=h.material)
        allfeet.append({k:audit[k] for k in ('samples','rigid','ink','outside_legacy_hub','cross_network')})
    stats['seven_foot_geometry']={k:sum(r[k] for r in allfeet) for k in allfeet[0]}
    stats.update(unobstructed_total_ml_s=float(normal['flow'].sum()*1e6),ring_edge_occluded_ml_s=float(occluded['flow'].sum()*1e6),
       externally_compressed_ml_s=float(compressed['flow'].sum()*1e6),zero_head_max_flow_m3_s=float(abs(zero['flow']).max()))
    s=State.new();q=np.zeros((7,7,8));s.advance(q,np.ones((7,7)),30);assert s.store.min()>=0 and abs(s.residual())<1e-10
    for bad in (float('nan'),-1.):
        try: solve_foot(u,a,external=bad)
        except ValueError:pass
        else:raise AssertionError('bad input accepted')
    stats.update(elapsed_s=time.perf_counter()-t)
    return stats

class InheritedVascularTests(unittest.TestCase):
    def test_v45_full_numerical_and_geometry_oracle(self):
        stats=run()
        self.assertEqual(stats["cases"],24)
        self.assertEqual(stats["port_checks"],336)
        for group in ("additional_geometry","seven_foot_geometry"):
            for key in ("rigid","ink","outside_legacy_hub","cross_network"):
                self.assertEqual(stats[group][key],0)
