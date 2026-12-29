"""One-way lungs with a full branching airway tree. SI.

Air path in each lung: inlet bronchus -> 11 forks -> parabronchi -> 11 joins -> outlet bronchus.
The air capillaries that hold nearly all of the surface are 8 micrometres wide. They cannot be drawn,
so their surface comes from tissue volume and tube size: S/V = 2 * void share / radius.
"""
import numpy as np
from heptapod.genesis56.trees import grow, leaves, polyline, join
from heptapod.genesis55.core import unit

R_CAP, VOID, TISSUE = 4.0e-6, .38, .56      # air capillary radius, share of exchange tissue that is air, share of the lung that is exchange tissue


def build(forest, j, cloud, inlet, outlet, art, vein, nerve, levels=11, rng=None):
    rng = np.random.default_rng(100 + j); n = len(cloud); pick = rng.permutation(n); N = f"Lung {j+1}"; z = cloud[:, 2]; lo, hi = np.quantile(z, [.02, .98])
    low, high = cloud[z < lo + .56*(hi-lo)], cloud[z > lo + .44*(hi-lo)]
    A = grow(low, inlet[0], inlet[1], levels, seed=j, rmin=4e-4, asym=.25); B = grow(high, outlet[0], outlet[1], levels, seed=50+j, rmin=4e-4, asym=.25)
    forest.add(f"{N} intake bronchi", "respiratory", "airway wall", "bronchi", A); forest.add(f"{N} exhaust bronchi", "respiratory", "airway out", "bronchi_out", B)
    a, b = leaves(A), leaves(B); pa, pb = A[0][a], B[0][b]; m = min(len(a), len(b)); ia = np.lexsort((pa[:, 1].round(2), pa[:, 0].round(2)))[:m]; ib = np.lexsort((pb[:, 1].round(2), pb[:, 0].round(2)))[:m]; ch, buds = [], []
    for x, y in zip(ia, ib):                                # exchange tubes link every last intake twig to an exhaust twig
        p, q = pa[x], pb[y]; mid = (p+q)/2 + rng.normal(0, .0035, 3); r = max(.0009, min(A[1][a[x]], B[1][b[y]])*.8); ch.append(polyline(np.array([p, p*.5+mid*.5, mid, q*.5+mid*.5, q]), r))
        ax = unit(q-p); e = unit(np.cross(ax, [1., 0, 0] if abs(ax[0]) < .8 else [0, 1., 0])); f = np.cross(ax, e); path = ch[-1][0]
        for i in range(6):                                 # pockets sit all around the tube wall
            t = (i+.5)/6*4; k = int(t); c = path[k] + (path[k+1]-path[k])*(t-k); g = i*2.4 + x; d = np.cos(g)*e + np.sin(g)*f; buds.append((np.array([c + d*r*.6, c + d*(r+.0034)]), np.array([r*.38, max(.0019, r*.62)]), np.array([-1, 0])))
    forest.add(f"{N} exchange tubes", "respiratory", "exchange tissue", "parabronchi", join(ch)); forest.add(f"{N} air chambers", "respiratory", "exchange light", "air_chamber", join(buds))
    h = [cloud[pick[k::3]] for k in range(3)]
    va = grow(h[0], art[0], art[1], levels, seed=200+j, rmin=2.5e-4); vv = grow(h[1], vein[0], vein[1], levels, seed=300+j, rmin=2.5e-4); nv = grow(h[2], nerve, .0030, 8, seed=400+j)
    forest.add(f"{N} pulmonary artery branches", "venous", "venous wall", "lung_vessels", va); forest.add(f"{N} pulmonary vein branches", "arterial", "arterial wall", "lung_vessels", vv); forest.add(f"{N} nerve branches", "nervous", "nerve", "organ_nerve", nv)
    return A, B, m


def generations(t):
    """Fork order of every node, counted from the root."""
    p, r, q = t; kids = np.bincount(q[q >= 0], minlength=len(p)); g = np.zeros(len(p), int)
    for i in range(len(p)):
        if q[i] >= 0: g[i] = g[q[i]] + (kids[q[i]] > 1)
    return g


def pressure_drop(t, flow, mu=1.85e-5, rho=1.14):
    """Mean root-to-leaf loss (Pa) with flow split by radius cubed."""
    p, r, q = t; n = len(p); share = np.zeros(n); share[leaves(t)] = 1.
    w = r**3; Q = np.zeros(n); Q[0] = flow; s = np.zeros(n); np.add.at(s, q[q >= 0], w[q >= 0]); loss = np.zeros(n)
    for i in range(1, n):
        Q[i] = Q[q[i]]*w[i]/s[q[i]]; L = np.linalg.norm(p[i]-p[q[i]]); v = Q[i]/(np.pi*r[i]**2); re = 2*rho*v*r[i]/mu; f = 64/max(re, 1) if re < 2300 else .316/re**.25; loss[i] = loss[q[i]] + f*L/(2*r[i])*.5*rho*v*v
    return float(loss[leaves(t)].mean())


def exchange(volume_m3, o2_max_L_s, barrier=.35e-6):
    S = volume_m3*TISSUE*2*VOID/R_CAP; need = o2_max_L_s*1e-3*barrier/(4.1e-16*2500)
    # smallest useful tube: rigid tissue resists the surface tension that would shut it
    return dict(area_m2=S, needed_at_max_m2=need, reserve=S/need, air_capillaries=float(volume_m3*TISSUE*VOID/(np.pi*R_CAP**2*2.5e-4)), closing_pressure_kPa=2*.025/R_CAP/1e3)
