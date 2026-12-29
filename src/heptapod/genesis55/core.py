"""Small NumPy-only geometry kernel: curves, sweeps, distance fields, surface nets. SI."""
import numpy as np

TAU = 2 * np.pi


def pchip(x, y):
    """Monotone cubic interpolant (Fritsch-Carlson); no overshoot between knots."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    h = np.diff(x); d = np.diff(y) / h
    m = np.zeros_like(y)
    s = d[:-1] * d[1:] > 0
    w1 = 2 * h[1:] + h[:-1]; w2 = h[1:] + 2 * h[:-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        m[1:-1] = np.where(s, (w1 + w2) / (w1 / d[:-1] + w2 / d[1:]), 0)
    m[0] = d[0]; m[-1] = d[-1]

    def f(q):
        q = np.clip(np.asarray(q, float), x[0], x[-1])
        i = np.clip(np.searchsorted(x, q, side="right") - 1, 0, len(h) - 1)
        t = (q - x[i]) / h[i]; t2 = t * t; t3 = t2 * t
        return ((2*t3 - 3*t2 + 1) * y[i] + (t3 - 2*t2 + t) * h[i] * m[i]
                + (-2*t3 + 3*t2) * y[i+1] + (t3 - t2) * h[i] * m[i+1])
    return f


def unit(v, axis=-1):
    v = np.asarray(v, float)
    return v / np.maximum(np.linalg.norm(v, axis=axis, keepdims=True), 1e-12)


def length(p):
    return float(np.linalg.norm(np.diff(np.asarray(p, float), axis=0), axis=1).sum())


def resample(p, n):
    p = np.asarray(p, float)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    q = np.linspace(0, s[-1], n)
    return np.stack([np.interp(q, s, p[:, k]) for k in range(p.shape[1])], 1)


def smooth(p, rounds=2):
    """Chaikin corner cutting; endpoints are kept."""
    p = np.asarray(p, float)
    for _ in range(rounds):
        if len(p) < 3:
            return p
        a = .75 * p[:-1] + .25 * p[1:]; b = .25 * p[:-1] + .75 * p[1:]
        p = np.vstack((p[:1], np.stack((a, b), 1).reshape(-1, 3)[1:-1], p[-1:]))
    return p


def frames(p, up=None):
    """Tangent and rotation-minimizing normals along a polyline."""
    p = np.asarray(p, float); t = unit(np.gradient(p, axis=0))
    if up is not None:
        n = np.asarray(up, float); n = np.broadcast_to(n, p.shape)
        n = unit(n - (n * t).sum(1)[:, None] * t)
        return t, n, np.cross(t, n)
    n = np.empty_like(p); a = np.eye(3)[np.argmin(abs(t[0]))]
    n[0] = unit(a - a @ t[0] * t[0])
    for i in range(1, len(p)):
        v = n[i-1] - n[i-1] @ t[i] * t[i]
        n[i] = unit(v)
    return t, n, np.cross(t, n)


def sweep(p, r, sides=8, r2=None, up=None, caps=True, square=1.):
    """Closed tube around polyline p; r and r2 are semi-axes along n and b. square<1 fills the corners."""
    p = np.asarray(p, float); m = len(p)
    r = np.broadcast_to(np.asarray(r, float), (m,)); r2 = r if r2 is None else np.broadcast_to(np.asarray(r2, float), (m,))
    t, n, b = frames(p, up); a = np.arange(sides) * TAU / sides; f = lambda x: np.sign(x) * np.abs(np.where(np.abs(x) < 1e-9, 0, x))**square
    v = p[:, None] + r[:, None, None] * f(np.cos(a))[None, :, None] * n[:, None] + r2[:, None, None] * f(np.sin(a))[None, :, None] * b[:, None]
    v = v.reshape(-1, 3)
    i, k = np.meshgrid(np.arange(m-1), np.arange(sides), indexing="ij")
    q = [i*sides+k, i*sides+(k+1) % sides, (i+1)*sides+(k+1) % sides, (i+1)*sides+k]
    f = np.concatenate((np.stack((q[0], q[1], q[2]), -1).reshape(-1, 3), np.stack((q[0], q[2], q[3]), -1).reshape(-1, 3)))
    if caps:
        c = len(v); v = np.vstack((v, p[0], p[-1])); k = np.arange(sides); o = (m-1) * sides
        f = np.vstack((f, np.stack((np.full(sides, c), (k+1) % sides, k), 1), np.stack((np.full(sides, c+1), o+k, o+(k+1) % sides), 1)))
    return v, f


def loft(rings, closed=True, caps=True):
    """Skin a stack of equal-length rings, shape (m, k, 3)."""
    rings = np.asarray(rings, float); m, s, _ = rings.shape; v = rings.reshape(-1, 3)
    kk = s if closed else s - 1
    i, k = np.meshgrid(np.arange(m-1), np.arange(kk), indexing="ij"); k1 = (k+1) % s
    f = np.concatenate((np.stack((i*s+k, i*s+k1, (i+1)*s+k1), -1).reshape(-1, 3), np.stack((i*s+k, (i+1)*s+k1, (i+1)*s+k), -1).reshape(-1, 3)))
    if caps and closed:
        c = len(v); v = np.vstack((v, rings[0].mean(0), rings[-1].mean(0))); k = np.arange(s); o = (m-1)*s
        f = np.vstack((f, np.stack((np.full(s, c), (k+1) % s, k), 1), np.stack((np.full(s, c+1), o+k, o+(k+1) % s), 1)))
    return v, f


def ellipsoid(c, r, nu=10, nv=16, R=None):
    u = np.linspace(0, np.pi, nu + 1)[1:-1]; w = np.arange(nv) * TAU / nv
    rings = np.stack([np.stack((np.sin(x)*np.cos(w), np.sin(x)*np.sin(w), np.full(nv, -np.cos(x))), 1) for x in u])
    v, f = loft(rings, caps=True); v[-2] = [0, 0, -1]; v[-1] = [0, 0, 1]
    v = v * np.asarray(r, float)
    if R is not None:
        v = v @ np.asarray(R).T
    return v + np.asarray(c, float), f


def merge(ms):
    vs, fs, o = [], [], 0
    for v, f in ms:
        vs.append(v); fs.append(f + o); o += len(v)
    return np.vstack(vs), np.vstack(fs)


def volume(v, f):
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6)


def area(v, f):
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2)


def orient(v, f):
    return (v, f if volume(v, f) >= 0 else f[:, ::-1])


def ell_field(p, c, r, R=None):
    """First-order signed distance to an ellipsoid (exact on the surface)."""
    q = p - np.asarray(c, np.float32)
    if R is not None:
        q = q @ np.asarray(R, np.float32)
    r = np.asarray(r, np.float32)
    k0 = np.linalg.norm(q / r, axis=-1); k1 = np.linalg.norm(q / (r*r), axis=-1)
    return np.where(k1 > 1e-6, k0 * (k0 - 1) / np.maximum(k1, 1e-6), -r.min())


def line_field(p, path, r=0., chunk=400000):
    """Distance to a polyline minus (per-point) radius. p is (...,3)."""
    path = np.asarray(path, np.float32); r = np.broadcast_to(np.asarray(r, np.float32), (len(path),))
    sh = p.shape[:-1]; q = p.reshape(-1, 3).astype(np.float32); out = np.full(len(q), 1e3, np.float32)
    for a, b, ra, rb in zip(path[:-1], path[1:], r[:-1], r[1:]):
        d = b - a; dd = float(d @ d)
        if dd < 1e-14:
            continue
        t = np.clip((q - a) @ d / dd, 0, 1)
        np.minimum(out, np.linalg.norm(q - a - t[:, None] * d, axis=1) - (ra + (rb - ra) * t), out=out)
    return out.reshape(sh)


class TubeMap:
    """Distance to many tubes on a fine grid, exact near the tubes and capped far away."""
    def __init__(self, tubes, lo, hi, h=.016, cap=.10):
        self.lo = np.asarray(lo, float); self.h = h; self.cap = cap
        self.n = np.ceil((np.asarray(hi, float) - self.lo) / h).astype(int) + 1
        self.d = np.full(self.n, cap, np.float32)
        for path, r in tubes:
            path = np.asarray(path, float); r = np.broadcast_to(np.asarray(r, float), (len(path),))
            for a, b, ra, rb in zip(path[:-1], path[1:], r[:-1], r[1:]):
                e = max(ra, rb) + cap; i0 = np.maximum(np.floor((np.minimum(a, b) - e - self.lo) / h).astype(int), 0); i1 = np.minimum(np.ceil((np.maximum(a, b) + e - self.lo) / h).astype(int) + 1, self.n)
                if np.any(i1 <= i0):
                    continue
                X = [(self.lo[k] + h * np.arange(i0[k], i1[k]) - a[k]).astype(np.float32) for k in range(3)]; d = b - a; dd = d @ d
                if dd < 1e-14:
                    continue
                t = np.clip((X[0][:, None, None]*d[0] + X[1][None, :, None]*d[1] + X[2][None, None, :]*d[2]) / dd, 0, 1).astype(np.float32)
                q = np.sqrt((X[0][:, None, None] - t*d[0])**2 + (X[1][None, :, None] - t*d[1])**2 + (X[2][None, None, :] - t*d[2])**2) - (ra + (rb-ra)*t)
                sl = tuple(slice(u, v) for u, v in zip(i0, i1)); self.d[sl] = np.minimum(self.d[sl], q)

    def __call__(self, p):
        q = (np.asarray(p, np.float32) - self.lo.astype(np.float32)) / self.h; i = np.clip(np.floor(q).astype(np.int32), 0, self.n - 2); f = np.clip(q - i, 0, 1)
        out = 0.
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1):
                    w = (f[..., 0] if a else 1-f[..., 0]) * (f[..., 1] if b else 1-f[..., 1]) * (f[..., 2] if c else 1-f[..., 2])
                    out = out + w * self.d[i[..., 0]+a, i[..., 1]+b, i[..., 2]+c]
        return out


def smin(a, b, k):
    h = np.clip(.5 + .5 * (b - a) / k, 0, 1)
    return b * (1 - h) + a * h - k * h * (1 - h)


def grid(lo, hi, h):
    lo = np.asarray(lo, float); n = np.maximum(3, np.ceil((np.asarray(hi, float) - lo) / h).astype(int) + 1)
    ax = [(lo[k] + h * np.arange(n[k])).astype(np.float32) for k in range(3)]
    return np.stack(np.meshgrid(*ax, indexing="ij"), -1), lo, n


def surface_nets(F, lo, h, relax=0):
    """Naive surface nets for F<0 inside. Returns an outward oriented mesh."""
    F = np.asarray(F, np.float32); s = F < 0
    n = np.array(F.shape)
    c = np.zeros(n - 1, np.uint8)
    corners = [(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
    sl = lambda o: tuple(slice(o[a], n[a] - 1 + o[a]) for a in range(3))
    for o in corners:
        c += s[sl(o)]
    act = (c > 0) & (c < 8); idx = np.argwhere(act)
    if not len(idx):
        return np.zeros((0, 3)), np.zeros((0, 3), int)
    ids = np.full(act.shape, -1, np.int64); ids[act] = np.arange(len(idx))
    acc = np.zeros((len(idx), 3)); cnt = np.zeros(len(idx))
    for a in range(3):
        for u in (0, 1):
            for w in (0, 1):
                o = [0, 0, 0]; oth = [k for k in range(3) if k != a]; o[oth[0]] = u; o[oth[1]] = w
                p = idx + o; q = p.copy(); q[:, a] += 1
                fa = F[tuple(p.T)]; fb = F[tuple(q.T)]; m = (fa < 0) != (fb < 0)
                t = np.zeros(len(idx)); t[m] = fa[m] / (fa[m] - fb[m])
                e = np.asarray(o, float)[None].repeat(len(idx), 0); e[:, a] = t
                acc[m] += e[m]; cnt[m] += 1
    v = np.asarray(lo) + h * (idx + acc / cnt[:, None])
    faces = []
    for a in range(3):
        b, d = (a + 1) % 3, (a + 2) % 3
        A = [slice(None)]*3; B = [slice(None)]*3; A[a] = slice(0, -1); B[a] = slice(1, None)
        cr = s[tuple(A)] != s[tuple(B)]
        e = np.argwhere(cr); ok = (e[:, b] > 0) & (e[:, d] > 0) & (e[:, b] < n[b]-1) & (e[:, d] < n[d]-1); e = e[ok]
        def cell(db, dd):
            q = e.copy(); q[:, b] -= db; q[:, d] -= dd; return ids[tuple(q.T)]
        q = np.stack((cell(1, 1), cell(0, 1), cell(0, 0), cell(1, 0)), 1)
        flip = ~s[tuple(e.T)]; q[flip] = q[flip][:, ::-1]
        faces += [q[:, [0, 1, 2]], q[:, [0, 2, 3]]]
    f = np.vstack(faces)
    for _ in range(relax):
        v = laplacian(laplacian(v, f, .5), f, -.54)     # Taubin pair: smooths without shrinking
    return orient(v, f)


def largest(f):
    """Remove detached crumbs: flood fill from the deepest voxel."""
    s = f < 0; seed = np.unravel_index(np.argmin(f), f.shape); m = np.zeros_like(s); m[seed] = True; last = 0
    while m.sum() != last:
        last = m.sum(); g = m.copy()
        for a in range(3):
            A = [slice(None)]*3; B = [slice(None)]*3; A[a] = slice(1, None); B[a] = slice(None, -1)
            g[tuple(A)] |= m[tuple(B)]; g[tuple(B)] |= m[tuple(A)]
        m = g & s
    return np.where(s & ~m, np.abs(f) + 1e-4, f)


def laplacian(v, f, w):
    e = np.vstack((f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]])); s = np.zeros_like(v); n = np.zeros(len(v))
    np.add.at(s, e[:, 0], v[e[:, 1]]); np.add.at(n, e[:, 0], 1); np.add.at(s, e[:, 1], v[e[:, 0]]); np.add.at(n, e[:, 1], 1)
    return v + w * (s / np.maximum(n, 1)[:, None] - v)


def rotz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.]])
