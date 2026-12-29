"""Branching networks stored as nodes with a parent, not as triangles. SI.

A node is a point with a radius; the piece between a node and its parent is one tube segment.
Daughter radii follow Murray's law, r0^3 = r1^3 + r2^3, with the flow split by tissue served.
"""
import numpy as np
from heptapod.genesis55.core import unit


class Forest:
    """All fine branches of the body. Each entry is one named tree in one instance group."""
    def __init__(self):
        self.items = []

    def add(self, name, system, material, info, nodes, group="body"):
        p, r, q = nodes
        if len(p) > 1:
            self.items.append(dict(name=name, system=system, material=material, info=info, group=group,
                                   p=np.asarray(p, np.float32), r=np.asarray(r, np.float32), parent=np.asarray(q, np.int32)))

    def segments(self, instances=True):
        return int(sum((x["parent"] >= 0).sum() * (7 if instances and x["group"] == "limb" else 1) for x in self.items))


def grow(cloud, root, r0, levels, direction=None, rmin=1.5e-4, seed=0, reach=.62, warp=None, fine=.05, asym=.35, stem=None):
    """Fill a point cloud with a binary tree that starts at root.

    The served tissue is cut in two along its longest axis, unevenly (asym), and each half gets a
    daughter. Growth can run in unrolled coordinates; `warp` then maps every node to the body, so
    that a tree wraps around a bone or a wall instead of cutting through it.
    """
    rng = np.random.default_rng(seed); P, R, Q = [np.asarray(root, float)], [r0], [-1]
    if stem is not None:                                   # prescribed first pieces
        for s in stem:
            P.append(np.asarray(s, float)); R.append(r0); Q.append(len(P) - 2)
    cloud = np.asarray(cloud, float)
    if direction is None:
        direction = cloud.mean(0) - P[-1]
    stack = [(cloud, len(P) - 1, unit(direction), r0, levels)]
    while stack:
        c, at, d0, r, lev = stack.pop()
        if lev == 0 or len(c) < 2 or r < rmin:
            continue
        a = P[at]; m = c.mean(0); b = a + (reach if lev > 1 else .85) * (m - a); L = np.linalg.norm(b - a)
        if L < 1e-6:
            continue
        if L > fine:                                       # bend long pieces so that joints stay smooth
            k = min(4, int(L / fine) + 1); h = a + d0 * L * .38
            for t in np.linspace(0, 1, k + 1)[1:-1]:
                P.append((1-t)**2*a + 2*t*(1-t)*h + t*t*b); R.append(r); Q.append(at); at = len(P) - 1
            d1 = b - h
        else:
            d1 = b - a
        P.append(b); R.append(r); Q.append(at); at = len(P) - 1
        q = c - m; ax = np.linalg.eigh(q.T @ q)[1][:, -1]; ax = ax + rng.normal(0, .18, 3); s = q @ ax
        f = .5 + asym * (rng.random() - .5); k = s > np.quantile(s, 1 - f)
        if k.all() or not k.any():
            continue
        f = k.mean(); d1 = unit(d1)
        stack += [(c[k], at, d1, r * f**(1/3), lev - 1), (c[~k], at, d1, r * (1-f)**(1/3), lev - 1)]
    P = np.array(P)
    if warp is not None:
        P = warp(P)
    return P, np.array(R), np.array(Q)


def polyline(p, r):
    """A plain chain of nodes."""
    p = np.asarray(p, float); n = len(p)
    return p, np.broadcast_to(np.asarray(r, float), (n,)).copy(), np.arange(n) - 1


def join(ts):
    P, R, Q, o = [], [], [], 0
    for p, r, q in ts:
        P.append(p); R.append(r); Q.append(np.where(q >= 0, q + o, -1)); o += len(p)
    return np.vstack(P), np.concatenate(R), np.concatenate(Q)


def refine(t, step):
    """Split long segments so that they can be laid onto a curved surface."""
    p, r, q = t; P, R, Q = [], [], []; new = np.empty(len(p), int)
    for i in range(len(p)):
        if q[i] < 0:
            P.append(p[i]); R.append(r[i]); Q.append(-1); new[i] = len(P) - 1; continue
        at = new[q[i]]; a = p[q[i]]; n = max(1, int(np.ceil(np.linalg.norm(p[i] - a) / step)))
        for k in range(1, n + 1):
            P.append(a + (p[i] - a) * k / n); R.append(r[i]); Q.append(at); at = len(P) - 1
        new[i] = at
    return np.array(P), np.array(R), np.array(Q)


def nearest(x, y, chunk=400):
    """Index of the nearest y for every x."""
    x = np.asarray(x, np.float32); y = np.asarray(y, np.float32); out = np.empty(len(x), int); yy = (y*y).sum(1)
    for i in range(0, len(x), chunk):
        out[i:i+chunk] = (yy - 2 * x[i:i+chunk] @ y.T).argmin(1)
    return out


def snap(t, cloud, step=.045, blend=1.):
    """Lay a tree onto a shell of points (the wall of a hollow organ). The root stays."""
    p, r, q = refine(t, step); k = q >= 0; s = cloud[nearest(p[k], cloud)]
    p = p.copy(); p[k] += blend * (s - p[k])
    return p, r, q


def smooth_nodes(t, rounds=1):
    """Pull chain nodes toward the middle of parent and child."""
    p, r, q = t; p = p.copy(); kids = np.bincount(q[q >= 0], minlength=len(p)); child = np.full(len(p), -1); child[q[q >= 0]] = np.flatnonzero(q >= 0)
    k = (kids == 1) & (q >= 0)
    for _ in range(rounds):
        p[k] = .5 * p[k] + .25 * (p[q[k]] + p[child[k]])
    return p, r, q


def leaves(t):
    p, r, q = t; k = np.ones(len(p), bool); k[q[q >= 0]] = False
    return np.flatnonzero(k & (q >= 0))


def runs(q):
    """Number of unforked pieces of a tree. That is what a person would count as branches."""
    k = q >= 0; kids = np.bincount(q[k], minlength=len(q)); return int((k & ((kids[np.maximum(q, 0)] > 1) | (q[np.maximum(q, 0)] < 0))).sum())


def murray_error(t):
    """Worst relative error of r0^3 = sum(r^3) at the forks."""
    p, r, q = t; s = np.zeros(len(p)); np.add.at(s, q[q >= 0], r[q >= 0]**3); k = np.bincount(q[q >= 0], minlength=len(p)) > 1
    return float(np.abs(s[k] / r[k]**3 - 1).max()) if k.any() else 0.


def stats(items):
    n = L = A = V = 0.; rmin = 9.
    for x in items:
        k = x["parent"] >= 0; l = np.linalg.norm(x["p"][k] - x["p"][x["parent"][k]], axis=1); m = 7 if x["group"] == "limb" else 1; r = x["r"][k]
        n += m*k.sum(); L += m*l.sum(); A += m*(2*np.pi*r*l).sum(); V += m*(np.pi*r*r*l).sum(); rmin = min(rmin, float(r.min()))
    return dict(branches=sum((7 if t["group"] == "limb" else 1)*runs(t["parent"]) for t in items), segments=int(n), length_m=float(L), surface_m2=float(A), volume_L=float(V*1e3), thinnest_mm=float(2e3*rmin))


def tubes(t, sides=4, rcut=0.):
    """Triangles for the exported model file; pieces thinner than rcut are skipped."""
    p, r, q = t; k = np.flatnonzero((q >= 0) & (r >= rcut)); a, b = p[q[k]], p[k]; d = unit(b - a); u = np.cross(d, np.where(np.abs(d[:, 2:3]) < .8, [[0, 0, 1.]], [[1., 0, 0]])); u = unit(u); w = np.cross(d, u); n = len(k)
    if not n:
        return np.zeros((0, 3)), np.zeros((0, 3), int)
    an = np.arange(sides) * 2*np.pi/sides; c = np.cos(an)[None, :, None]*u[:, None] + np.sin(an)[None, :, None]*w[:, None]; v = np.concatenate((a[:, None] + r[k][:, None, None]*c, b[:, None] + r[k][:, None, None]*c), 1).reshape(-1, 3)
    i = np.arange(sides); j = (i+1) % sides; f = np.vstack((np.stack((i, j, j+sides), 1), np.stack((i, j+sides, i+sides), 1))); f = (f[None] + (np.arange(n)*2*sides)[:, None, None]).reshape(-1, 3)
    return v, f
