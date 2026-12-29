"""Vessel routing through the packed trunk, and space-filling trees inside organs."""
import heapq
import numpy as np
from heptapod.genesis55.core import grid, line_field, smooth, resample, length
from heptapod.genesis55 import organs as O

NB = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)])
NL = np.linalg.norm(NB, axis=1)


class Router:
    """A* on a cost grid. Vessels prefer the films between organs and may not cross fixed parts."""
    def __init__(self, K, h=.04):
        self.K = K; self.h = h
        self.p, self.lo, self.n = grid([-1.2, -1.2, 2.44], [1.2, 1.2, 9.4], h)
        g = np.stack([O.raw_field(o, self.p) - w for o, w in zip(K.O, K.w)]).astype(np.float32)
        self.own = g.argmin(0); s = g.min(0); self.own[s > 0] = -1
        c = O.coelom_field(self.p); f = O.fixed_field(K.R, self.p)
        self.free = np.minimum(-c, f)                         # room to the wall or a fixed part
        self.depth = np.maximum(-s, 0)
        self.used = np.full(self.p.shape[:3], 1e3, np.float32)  # distance to vessels already placed
        self.count = 0

    def cell(self, q):
        return tuple(np.clip(np.round((np.asarray(q) - self.lo) / self.h).astype(int), 0, self.n - 1))

    def path(self, start, tree, r, allow=(), pts=None):
        """Cheapest path from point start to the nearest of the tree points."""
        tree = np.asarray(tree, float); goals = {}
        for i, q in enumerate(tree):
            goals.setdefault(self.cell(q), i)
        gc = np.array(list(goals)); s = self.cell(start)
        need = r + .010
        cost = 1 + 26 * np.minimum(self.depth / .05, 3)
        for a in allow:
            cost = np.where(self.own == a, 1.6, cost)
        cost = cost + 150 * np.clip((need - self.free) / .02, 0, 4) + 200 * np.clip((need - self.used) / .02, 0, 4)
        for g in goals:                                      # the parent vessel itself is reachable
            cost[g] = min(cost[g], 3.)
        H = lambda c: self.h * np.sqrt(((gc - c)**2).sum(1).min())
        best = {s: 0.}; prev = {}; heap = [(H(np.array(s)), s)]; done = set()
        while heap:
            _, c = heapq.heappop(heap)
            if c in done:
                continue
            done.add(c)
            if c in goals:
                break
            for d, l in zip(NB, NL):
                q = (c[0]+d[0], c[1]+d[1], c[2]+d[2])
                if min(q) < 0 or q[0] >= self.n[0] or q[1] >= self.n[1] or q[2] >= self.n[2] or q in done:
                    continue
                v = best[c] + l * self.h * .5 * (cost[q] + cost[c])
                if v < best.get(q, 1e9):
                    best[q] = v; prev[q] = c; heapq.heappush(heap, (v + H(np.array(q)), q))
        else:
            raise RuntimeError("no route")
        i = goals[c]; w = [c]
        while c != s:
            c = prev[c]; w.append(c)
        w = self.lo + self.h * np.array(w[::-1], float)
        w = np.vstack((np.asarray(start, float)[None], w[1:-1], tree[i][None])) if len(w) > 2 else np.vstack((start, tree[i]))
        return w, i

    def block(self, path, r):
        a = np.asarray(path); lo = self.cell(a.min(0) - .25); hi = self.cell(a.max(0) + .25)
        sl = tuple(slice(l, h + 1) for l, h in zip(lo, hi))
        self.used[sl] = np.minimum(self.used[sl], line_field(self.p[sl], a, r))


def tidy(p, n=None):
    """Shorten grid staircases, then round the corners."""
    q = resample(p, max(4, int(length(p) / .07)))
    for _ in range(3):
        q[1:-1] = .25*q[:-2] + .5*q[1:-1] + .25*q[2:]
    return smooth(q, 2)


class Tree:
    """Vessels that join the nearest existing trunk; radii obey Murray's law for the summed flow."""
    def __init__(self, name, system, router, roots, r_of, material):
        self.name, self.system, self.R, self.r_of, self.material = name, system, router, r_of, material
        self.pts = [np.asarray(q, float) for q in roots]; self.root = len(self.pts)
        self.edges = []            # dict(path, flow, parent)
        self.owner = [-1] * self.root

    def add(self, target, start, flow, allow=()):
        r = float(self.r_of(flow))
        w, i = self.R.path(start, np.array(self.pts), r, allow)
        p = tidy(w); e = dict(target=target, path=p, flow=flow, parent=self.owner[i], join=p[-1])
        k = self.owner[i]
        while k >= 0:
            self.edges[k]["flow"] += flow; k = self.edges[k]["parent"]
        self.edges.append(e); n = len(self.edges) - 1
        for q in p[1:-1:4]:
            self.pts.append(q); self.owner.append(n)
        self.R.block(p, r)
        return e

    def tubes(self):
        """(name, path, radius profile). A trunk keeps its full radius from the first join downstream."""
        out = []
        for n, e in enumerate(self.edges):
            kids = [k for k in self.edges if k["parent"] == n]; own = e["flow"] - sum(k["flow"] for k in kids)
            p = e["path"]; f = np.full(len(p), own)
            for k in kids:
                i = int(np.argmin(np.linalg.norm(p - k["join"], axis=1))); f[i:] += k["flow"]
            out.append((f"{self.name} · {e['target']}", p, np.array([self.r_of(x) for x in f])))
        return out


def bisect_tree(points, hilum, r0, levels, rmin=.0015):
    """Binary tree from a hilum through a point cloud; each daughter pair keeps sum(r^3)."""
    out = []
    def grow(cloud, a, da, r, lev):
        if lev == 0 or len(cloud) < 4 or r < rmin:
            return
        c = cloud.mean(0); b = a + .62 * (c - a) if lev > 1 else a + .8 * (c - a)
        n = 4; t = np.linspace(0, 1, n)[:, None]; m = a + da * .33 * np.linalg.norm(b - a)
        out.append(((1-t)**2*a + 2*t*(1-t)*m + t*t*b, r)); d = b - m; d = d / max(np.linalg.norm(d), 1e-9)
        q = cloud - c; ax = np.linalg.eigh(q.T @ q)[1][:, -1]; s = q @ ax; k = s > np.median(s)
        for h in (k, ~k):
            grow(cloud[h], b, d, r * 2**(-1/3), lev - 1)
    c = points.mean(0); d = c - hilum
    grow(points, np.asarray(hilum, float), d / max(np.linalg.norm(d), 1e-9), r0, levels)
    return out


def relax(tubes, fixed, related, rounds=240):
    """Push neighbouring vessels apart until none overlap. Ends stay on their organ or parent vessel.

    tubes: list of dict(tree, path, r, parent index or -1); fixed: list of (name, path, r).
    """
    P0 = [resample(t["path"], max(6, int(length(t["path"]) / .024))) for t in tubes]
    R0 = [np.interp(np.linspace(0, 1, len(p)), np.linspace(0, 1, len(t["r"])), t["r"]) for p, t in zip(P0, tubes)]
    FP, FR, FN = [], [], []
    for k, (n, p, r) in enumerate(fixed):
        m = max(6, int(length(p) / .02)); FP.append(resample(p, m)); FR.append(np.interp(np.linspace(0, 1, m), np.linspace(0, 1, len(p)), np.broadcast_to(r, (len(p),)))); FN.append(np.full(m, k))
    FP, FR, FN = np.vstack(FP), np.concatenate(FR), np.concatenate(FN); names = [n for n, _, _ in fixed]
    trees = sorted({t["tree"] for t in tubes}); tid = [trees.index(t["tree"]) for t in tubes]
    for it in range(rounds):
        Q = np.vstack(P0); QR = np.concatenate(R0); QT = np.concatenate([np.full(len(p), i) for p, i in zip(P0, tid)]); moved = 0.
        for i, t in enumerate(tubes):
            p, r = P0[i], R0[i]; push = np.zeros_like(p)
            lo, hi = p.min(0) - .15, p.max(0) + .15
            for X, XR, half, keep in ((Q, QR, .5, QT != tid[i]), (FP, FR, 1., ~np.isin(FN, [k for k, n in enumerate(names) if n.startswith(related.get(t["tree"], ("~",)))]))):
                k = keep & np.all((X > lo) & (X < hi), 1)
                if not k.any():
                    continue
                d = p[:, None] - X[k][None]; L = np.linalg.norm(d, axis=-1); o = r[:, None] + XR[k][None] + .003 - L; j = o.argmax(1); a = np.arange(len(p)); v = np.maximum(o[a, j], 0)
                push += half * v[:, None] * d[a, j] / np.maximum(L[a, j], 1e-6)[:, None]
            w = np.minimum(np.arange(len(p)), 3) / 3.; push *= w[:, None]; push[-1] = 0
            n = np.linalg.norm(push, axis=1, keepdims=True); push *= np.minimum(1, .010 / np.maximum(n, 1e-9)); q = p + push
            g = .12 if it < rounds - 80 else .02; q[1:-1] = g*q[:-2] + (1-2*g)*q[1:-1] + g*q[2:]; moved = max(moved, float(n.max())); P0[i] = q
        for i, t in enumerate(tubes):                       # keep junctions closed
            if t["parent"] >= 0:
                q = P0[t["parent"]]; P0[i][-1] = q[np.linalg.norm(q - P0[i][-1], axis=1).argmin()]
        if moved < 5e-4:
            break
    return P0, R0
