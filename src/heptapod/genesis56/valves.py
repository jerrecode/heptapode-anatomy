"""Valves of two kinds, with a load check for each one.

Passive: thin leaflets in a small bulge. Flow opens them, back-pressure shuts them. No muscle.
Active:  a sphincter of ring-shaped muscle bundles that closes, and radial strips that open.
"""
import numpy as np
from heptapod.genesis55.core import TAU, sweep, unit, merge, resample, orient
from heptapod.genesis56.trees import polyline, join

MUSCLE = 2.5e5                 # Pa, striated ring muscle
SMOOTH = 3.0e5                 # Pa, vascular and gut smooth muscle
LEAF_LIMIT = 1.0e6             # Pa, working stress of collagen leaflets (they tear at several MPa)


def basis(u):
    u = unit(np.asarray(u, float)); e = unit(np.cross(u, [0, 0, 1.] if abs(u[2]) < .85 else [1., 0, 0])); return u, e, np.cross(u, e)


def leaflets(c, u, r, n=2, open_=.30, t=None, nu=7, nv=5):
    """Pocket leaflets: fixed edge on the wall, free edge near the middle, belly hanging downstream."""
    u, e, w = basis(u); c = np.asarray(c, float); t = max(.00035, .035*r) if t is None else t; out = []
    for k in range(n):
        a0, a1 = k*TAU/n + .03, (k+1)*TAU/n - .03; am = (a0+a1)/2; a = np.linspace(a0, a1, nu); s = np.linspace(-1, 1, nu); tip = 1 - s*s
        V = []
        for v in np.linspace(0, 1, nv):
            rad = r*(1 - v*(1-open_)*tip**.8*np.sin(np.pi/2*np.minimum(1, v+.25))); ax = r*(-.95*tip*(1-v) + .28*v + .25*np.sin(np.pi*v)*tip); ang = am + (a-am)*(1 - .10*v)
            V.append(c + (rad*np.cos(ang))[:, None]*e + (rad*np.sin(ang))[:, None]*w + ax[:, None]*u)
        V = np.array(V).reshape(-1, 3); f = []
        for i in range(nv-1):
            for j in range(nu-1):
                p = i*nu+j; f += [[p, p+1, p+nu+1], [p, p+nu+1, p+nu]]
        f = np.array(f); m = len(V); nr = np.zeros_like(V); fn = np.cross(V[f[:, 1]]-V[f[:, 0]], V[f[:, 2]]-V[f[:, 0]]); np.add.at(nr, f.ravel(), np.repeat(fn, 3, axis=0)); b = V - unit(nr)*t; edge = [*range(nu)] + [i*nu+nu-1 for i in range(1, nv)] + [(nv-1)*nu+j for j in range(nu-2, -1, -1)] + [i*nu for i in range(nv-2, 0, -1)]; g = []
        for x, y in zip(edge, edge[1:]+edge[:1]): g += [[x, m+y, y], [x, m+x, m+y]]
        out.append(orient(np.vstack((V, b)), np.vstack((f, f[:, ::-1]+m, g))))
    return out, t


class Valves:
    """Builds valves and keeps the catalogue that the report and the checks use."""
    def __init__(self, parts, forest):
        self.P, self.F, self.log = parts, forest, []

    def passive(self, name, system, c, u, r, dp, n=2, group="body", mat="valve", bulge=True, wall=None, where=""):
        """dp: back-pressure in Pa that the closed leaflets must hold."""
        ls, t = leaflets(c, u, r, n); need = dp*r/(2*LEAF_LIMIT)
        if need > t: ls, t = leaflets(c, u, r, n, t=need*1.15)
        for k, m in enumerate(ls): self.P.add(f"{name} leaflet {k+1}", system, mat, m, "passive_valve", group=group)
        u_, e, w = basis(u); a = np.linspace(0, TAU, 17); self.P.add(f"{name} hinge ring", system, "tendon", sweep(np.asarray(c) - u_*r*.10 + r*1.01*(np.cos(a)[:, None]*e + np.sin(a)[:, None]*w), max(.0006, .055*r), 5), "passive_valve", group=group)
        if bulge:                                          # sinus: room behind each leaflet, so that backflow catches it
            z = np.linspace(-1.1, 1.3, 9)[:, None]; pr = r*(1.04 + .20*np.exp(-((z[:, 0]-.25)/.55)**2)); self.P.add(f"{name} sinus", system, wall or mat, shell(np.asarray(c) + z*r*u_, pr, max(.0008, .09*r)), "sinus", group=group)
        self.log.append(dict(name=name, kind="passive", system=system, radius_mm=r*1e3, holds_kPa=2*LEAF_LIMIT*t/r/1e3, needs_kPa=dp/1e3, where=where or system, count=7 if group == "limb" else 1))

    def active(self, name, system, c, u, r, dp, group="body", mat="muscle", rings=3, thick=None, dilators=6, smooth=True, folds=True, nerve=True, where=""):
        """dp: pressure in Pa across the closed ring. Ring thickness follows from it (Laplace)."""
        c = np.asarray(c, float); u, e, w = basis(u); s = SMOOTH if smooth else MUSCLE; L = max(2.2*r, .012); rc = .45*r      # nearly shut
        t = max(dp*rc/s*1.6, .16*r, .0015) if thick is None else thick; b = L/rings/2; a = np.linspace(0, TAU, 21); ro = r*1.03
        for k in range(rings):
            z = (k - (rings-1)/2)*2*b; self.P.add(f"{name} ring {k+1}", system, mat, sweep(c + z*u + (ro+t/2)*(np.cos(a)[:, None]*e + np.sin(a)[:, None]*w), np.full(21, t*.5), 6, r2=np.full(21, b*.90), up=np.cos(a)[:, None]*e + np.sin(a)[:, None]*w), "active_valve", group=group)
        ms = []
        for k in range(dilators):
            q = (k+.5)*TAU/dilators; d = np.cos(q)*e + np.sin(q)*w; ms.append(sweep(np.array([c + d*(ro+t*.7), c + d*(ro+t*1.9) + u*b*.4, c + d*(ro+t*2.6+.3*r) + u*b*.9]), np.array([.10*r, .14*r, .06*r])+.0004, 5))
        if ms: self.P.add(f"{name} opener strips", system, "muscle light", merge(ms), "active_valve", group=group)
        if folds:                                          # soft pleats that make the closed ring tight
            fs = []
            for k in range(7):
                q = k*TAU/7; d = np.cos(q)*e + np.sin(q)*w; z = np.linspace(-1, 1, 4); fs.append(sweep(c + (z*L*.42)[:, None]*u + ((r*(.97 - .42*(1-z*z))))[:, None]*d, r*.12*(1-.6*z*z)+.0002, 4))
            self.P.add(f"{name} sealing folds", system, "mucosa", merge(fs), "sealing_fold", group=group)
        if nerve:
            ns = []
            for k in range(rings+1):
                z = (k - rings/2)*2*b*.96; q = np.linspace(0, TAU*.94, 13); ns.append(polyline(c + z*u + (ro+t+.0010)*(np.cos(q)[:, None]*e + np.sin(q)[:, None]*w), .0005))
            ns.append(polyline(np.array([c + (ro+t+.0012)*e + z*u for z in np.linspace(-rings*b, rings*b, 5)]), .0008)); self.F.add(f"{name} motor nerve", "nervous", "nerve", "motor_loop", join(ns), group)
        self.log.append(dict(name=name, kind="active", system=system, radius_mm=r*1e3, holds_kPa=s*t/rc/1e3, needs_kPa=dp/1e3, where=where or system, count=7 if group == "limb" else 1))

    def table(self):
        n = lambda k: sum(x["count"] for x in self.log if x["kind"] == k); bad = [x["name"] for x in self.log if x["holds_kPa"] < x["needs_kPa"]]; worst = min(self.log, key=lambda x: x["holds_kPa"]/max(x["needs_kPa"], 1e-9))
        g = {}
        for x in self.log: g.setdefault(x["system"], {"passive": 0, "active": 0})[x["kind"]] += x["count"]
        return dict(passive=n("passive"), active=n("active"), too_weak=bad, tightest=dict(name=worst["name"], reserve=worst["holds_kPa"]/worst["needs_kPa"]), by_system=g, valves=self.log)


def shell(path, r, t, sides=14):
    """Open tube with a real wall."""
    from heptapod.genesis55.core import orient
    v1, f1 = sweep(path, r, sides, caps=False); v2, f2 = sweep(path, np.asarray(r)-t, sides, caps=False); m = len(v1); i = np.arange(sides); j = (i+1) % sides; o = m-sides
    f = np.vstack((f1, f2[:, ::-1]+m, np.stack((i, m+i, m+j), 1), np.stack((i, m+j, j), 1), np.stack((o+i, m+o+j, m+o+i), 1), np.stack((o+i, o+j, m+o+j), 1))); v = np.vstack((v1, v2))
    n = np.cross(v1[f1[0, 1]]-v1[f1[0, 0]], v1[f1[0, 2]]-v1[f1[0, 0]]); d = v1[f1[0]].mean(0) - np.asarray(path[0])
    return v, (f if n @ d > 0 else f[:, ::-1])


def on_path(path, s):
    """Point, direction and index at fraction s of a polyline."""
    p = np.asarray(path, float); L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; x = s*L[-1]; c = np.array([np.interp(x, L, p[:, k]) for k in range(3)]); h = .012
    a = np.array([np.interp(max(x-h, 0), L, p[:, k]) for k in range(3)]); b = np.array([np.interp(min(x+h, L[-1]), L, p[:, k]) for k in range(3)]); return c, unit(b-a), x/L[-1]
