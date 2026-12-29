"""Bones with real shapes: carved from smooth solids, seated in joints, tied by ligaments. SI."""
import heapq
import numpy as np
from heptapod.genesis55 import plan as P, organs as O
from heptapod.genesis55.core import (TAU, ell_field, line_field, smin, grid, surface_nets, sweep, resample, smooth, unit,
                                      rotz, merge, ellipsoid, orient, loft, largest)
from heptapod.genesis55.limb import NSEG, scale as limb_scale

smax = O.smax
FUSED = 5                       # limb elements 1-5 are one rigid femur: every hip muscle inserts on it


def solid(f, lo, hi, h, relax=1, target=None):
    """Mesh the inside of field f(p); `target` limits the triangle count without losing thin parts."""
    p, lo, _ = grid(lo, hi, h); m = surface_nets(largest(f(p.astype(np.float32))), lo, h, relax=relax)
    return decimate(*m, target) if target and len(m[1]) > target else m


def decimate(v, f, target):
    """Quadric edge collapse (Garland-Heckbert) that keeps the surface closed."""
    v = [np.array(x) for x in v]; F = [list(map(int, x)) for x in f]; V = np.array(v); n = np.cross(V[f[:, 1]]-V[f[:, 0]], V[f[:, 2]]-V[f[:, 0]]); a = np.linalg.norm(n, axis=1); n = n / np.maximum(a, 1e-15)[:, None]
    p = np.column_stack((n, -(n*V[f[:, 0]]).sum(1))); K = p[:, :, None]*p[:, None]*a[:, None, None]; Q = np.zeros((len(v), 4, 4))
    for k in range(3): np.add.at(Q, f[:, k], K)
    Q = list(Q); inc = [set() for _ in v]
    for i, t in enumerate(F):
        for x in t: inc[x].add(i)
    alive = [True]*len(F); left = len(F); ver = [0]*len(v); heap = []
    def push(a, b):
        q = Q[a]+Q[b]; best = None
        for c in ((v[a]+v[b])/2, v[a], v[b]):
            h = np.append(c, 1.); e = float(h @ q @ h)
            if best is None or e < best[0]: best = (e, c)
        heapq.heappush(heap, (best[0] + 1e-9*float((v[a]-v[b]) @ (v[a]-v[b])), a, b, ver[a], ver[b], tuple(best[1])))
    for a, b in {tuple(sorted((t[i], t[(i+1) % 3]))) for t in F for i in range(3)}: push(a, b)
    while left > target and heap:
        _, a, b, va, vb, c = heapq.heappop(heap)
        if va != ver[a] or vb != ver[b]: continue
        c = np.array(c); na = {x for i in inc[a] for x in F[i]}; nb = {x for i in inc[b] for x in F[i]}; shared = inc[a] & inc[b]
        if len((na & nb) - {a, b}) != 2 or len(shared) != 2: continue
        bad = False
        for s, o in ((inc[a], a), (inc[b], b)):
            for i in s - shared:
                t = [v[x] for x in F[i]]; m0 = np.cross(t[1]-t[0], t[2]-t[0]); t[F[i].index(o)] = c; m1 = np.cross(t[1]-t[0], t[2]-t[0])
                if m0 @ m1 <= .15*np.sqrt((m0 @ m0)*(m1 @ m1)): bad = True; break
            if bad: break
        if bad: continue
        for i in shared:
            alive[i] = False; left -= 1
            for x in F[i]: inc[x].discard(i)
        for i in list(inc[b]): F[i][F[i].index(b)] = a; inc[a].add(i)
        inc[b] = set(); v[a] = c; Q[a] = Q[a]+Q[b]; ver[a] += 1; ver[b] += 1
        for x in {y for i in inc[a] for y in F[i]} - {a}: push(min(a, x), max(a, x))
    G = np.array([t for t, k in zip(F, alive) if k]); u, inv = np.unique(G, return_inverse=True); return orient(np.array(v)[u], inv.reshape(-1, 3))


def cap(p, a, b, ra, rb=None):
    return line_field(p, np.array([a, b], float), np.array([ra, ra if rb is None else rb]))


def place(mesh, c, u, out, s=1.):
    """Canonical axes: x = away from the body axis, y = sideways, z = along the column."""
    v, f = mesh; u = unit(u); x = unit(out - (out @ u) * u); y = np.cross(u, x)
    return (v * s) @ np.stack((x, y, u)) + c, f


def frame_point(q, c, u, out, s=1.):
    u = unit(u); x = unit(out - (out @ u) * u); return (np.asarray(q, float) * s) @ np.stack((x, np.cross(u, x), u)) + c


# --- column vertebra, canonical size: body radius .060, spacing 2H -------------------------------
def vertebra(H):
    """Body, arch around the nerve cord, side processes, four joint processes, rib seats."""
    n = -.090                                              # nerve cord axis, on the inner side
    def f(p):
        x, y, z = np.moveaxis(p, -1, 0); r = np.hypot(x, y); hb = .80*H
        waist = .046 + .014 * np.clip(np.abs(z) / hb, 0, 1)**2.2
        b = np.maximum(r - waist, np.abs(z) - hb); b = smax(b, .30 - np.sqrt(r*r + (np.abs(z) - hb - .295)**2), .003)   # dished end plates
        g = b
        for s in (-1, 1):
            ped = cap(p, (-.030, s*.034, .010), (n + .004, s*.0300, .010), .0135, .0095); lam = cap(p, (n + .004, s*.0300, .010), (n - .0265, s*.003, .000), .0095, .0085)
            g = smin(g, smin(ped, lam, .008), .010)
            tp = cap(p, (-.012, s*.040, -.004), (.004, s*.094, -.010), .0165, .0100); g = smin(g, tp, .014)
            up = cap(p, (n + .010, s*.0330, .012), (n + .016, s*.0400, H*.94), .0105, .0085); dn = cap(p, (n + .006, s*.0320, -.004), (n + .002, s*.0250, -H*.86), .0100, .0075)
            g = smin(g, smin(up, dn, .006), .007)
        sp = cap(p, (n - .022, 0, .002), (n - .031, 0, -.018), .0070, .0055); g = smin(g, sp, .006)
        canal = np.hypot(x - n, y) - .0215; g = smax(g, -canal, .003)
        for s in (-1, 1):                                 # rib seat on the side of the body
            g = smax(g, .012 - np.linalg.norm(p - np.array([.012, s*.066, .030], np.float32), axis=-1), .003)
        return g
    return solid(f, (-.150, -.115, -H*1.08), (.075, .115, H*1.08), .0066, target=1150)


def disc(H):
    """Lens-shaped cushion: fibre ring outside, soft core inside."""
    z = np.linspace(-1, 1, 7); ring = sweep(np.stack((0*z, 0*z, z*H*.235), 1), .0585*np.array([.90, .975, 1.0, 1.01, 1.0, .975, .90]), 16)
    return ring, ellipsoid((0, 0, 0), (.034, .034, H*.19), 6, 12)


def column(parts, R):
    z = O.Z_COL; H0 = (z[1] - z[0]) / 2; V = vertebra(H0); D, N = disc(H0); joints = []
    for j in range(7):
        c = np.array([O.column_axis(j, a) for a in z]); fr = []; sp = np.linalg.norm(np.diff(c, axis=0), axis=1)/(2*H0); st = np.r_[sp[0], (sp[1:]+sp[:-1])/2, sp[-1]]     # links grow where the spine leans
        for k, zz in enumerate(z):
            u = unit(O.column_axis(j, zz + .02) - O.column_axis(j, zz - .02)); out = unit(P.on_wall(O.wall_angle(P.ANG[j], zz), zz, .05) - c[k]); fr.append((c[k], u, out))
            taper = np.diag([1 - .16*(zz-z[0])/(z[-1]-z[0])]*2 + [st[k]]); m = (V[0] @ taper, V[1]); fr[-1] += (taper,)
            nm = "Sacral vertebra" if k == 0 else "Atlas vertebra" if k == len(z)-1 else "Vertebra"
            parts.add(f"{nm} {j+1}.{k+1}", "skeleton", "bone", place(m, *fr[-1][:3]), "vertebra")
            parts.add(f"Vertebra marrow {j+1}.{k+1}", "skeleton", "marrow", place((ellipsoid((0, 0, 0), (.030, .030, .62*H0), 6, 8)[0] @ taper, ellipsoid((0, 0, 0), (1, 1, 1), 6, 8)[1]), *fr[-1][:3]), "marrow")
        for k in range(len(z)-1):
            a, b = fr[k], fr[k+1]; m = (a[0]+b[0])/2; u = unit(b[0]-a[0]); t = a[3] @ np.diag([1, 1, sp[k]/st[k]])
            parts.add(f"Disc ring {j+1}.{k+1}", "skeleton", "cartilage", place((D[0] @ t, D[1]), m, u, a[2]), "disc"); parts.add(f"Disc core {j+1}.{k+1}", "skeleton", "elastin", place((N[0] @ t, N[1]), m, u, a[2]), "disc", nested=True)
            for s in (-1, 1):                              # facet joint pad between the joint processes
                q = frame_point(np.array([-.0800, s*.0325, .0]) @ t, m, u, a[2]); parts.add(f"Facet pad {j+1}.{k+1} {'left' if s < 0 else 'right'}", "skeleton", "cartilage", ellipsoid(q, (.0070, .0070, .0125), 5, 8), "facet")
            joints.append(float(np.linalg.norm(b[0]-a[0]) - 2*.80*H0))
        # long ligaments tie the whole column
        for nm, x, y, r in (("Outer long ligament", .0625, 0, .0075), ("Inner long ligament", -.0535, 0, .0045)):
            q = np.array([frame_point(np.array([x, y, 0]) @ a[3], *a[:3]) for a in fr]); parts.add(f"{nm} {j+1}", "skeleton", "tendon", sweep(resample(smooth(q, 1), 44), r*.55, 6, r2=r*1.9, up=np.array([np.cos(P.ANG[j]), np.sin(P.ANG[j]), 0])), "long_ligament")
    return joints


def ribs(parts):
    """Each arc is two bony ribs that meet in a springy cartilage bridge, seated on the vertebrae."""
    n = 0
    for k, zz in enumerate(O.Z_COL[7:19]):
        for j in range(7):
            a0, a1 = P.ANG[j], P.ANG[j] + TAU/7; mid = (a0+a1)/2; dep = lambda z: P.WALL*P.wall_scale(z) - .004
            def arc(a): u = (a-a0)/(a1-a0); z = zz + .030 + .050*np.sin(np.pi*u); return P.on_wall(O.wall_angle(a, z), z, dep(z))
            Rj = np.linalg.norm(O.column_axis(j, zz)[:2]); st = .060/Rj
            for s, (b0, b1) in enumerate(((a0+st, mid-.115), (a1-st, mid+.115))):
                a = np.linspace(b0, b1, 13); q = arc(a); col = O.column_axis(j if s == 0 else (j+1) % 7, zz + .030); d = unit(q[0] - col); q[0] = col + d*.0615*(1 - .16*(zz-3.36)/5.26); w = np.array([.0125, .0085, .0095, .0125, .0125] + [.0118]*6 + [.0122, .0135]); up = q - arc(a + 0*a) + np.stack((np.cos(a), np.sin(a), 0*a), 1)
                parts.add(f"Rib {k+1}.{j+1} {'right' if s == 0 else 'left'}", "skeleton", "bone", sweep(q, w*.62, 8, r2=w*1.25, up=up), "rib"); n += 1
            a = np.linspace(mid-.118, mid+.118, 9); up = np.stack((np.cos(a), np.sin(a), 0*a), 1); parts.add(f"Rib bridge {k+1}.{j+1}", "skeleton", "cartilage", sweep(arc(a), .0078, 8, r2=.0150, up=up), "rib_bridge")
    return n


def pelvis(parts, R):
    """Seven fused hip bones, joined by cartilage at the seams, each hung from its sacral vertebra."""
    h = np.array([P.HIP_R, 0, P.HIP_Z]); ax = P.limb_frame(np.array([0.]))[0][0]; r0 = .1385
    for j in range(7):
        M = rotz(P.ANG[j]).astype(np.float32); il, gi, gp = R[f"ilium{j}"][0] @ M, R[f"girdle{j}"][0] @ M, R[f"girdle{(j-1) % 7}"][0] @ M; seam = np.pi/7 - .012
        def f(p):
            g = np.linalg.norm(p - h, axis=-1) - .180
            iq = resample(il, 9); g = smin(g, line_field(p, iq, np.interp(np.linspace(0, 1, 9), [0, .35, .75, 1], [.066, .050, .048, .058])), .045)
            # wide wing for the levator origins, thin like a shoulder blade
            q = p - np.array([.905, 0, 3.12], np.float32); wing = ell_field(q, (0, 0, 0), (.028, .128, .175)); g = smin(g, wing, .060)
            for w in (gi, gp):
                ww = resample(w, 13); g = smin(g, line_field(p, ww, .050 + .018*np.abs(np.linspace(-1, 1, 13))**1.5), .030)
            d = p - h; r = np.linalg.norm(d, axis=-1); c = (d @ ax.astype(np.float32)); g = smax(g, r0 - r, .004); g = smax(g, np.where(r < .24, c + .020, -.1), .008)
            return np.maximum(g, np.abs(np.arctan2(p[..., 1], p[..., 0])) - seam)
        v, t = solid(f, (.50, -.40, 2.62), (1.06, .40, 3.51), .0150, target=3000); parts.add(f"Hip bone {j+1}", "skeleton", "bone", (v @ M.T, t), "hip")
        a = P.ANG[j] + np.pi/7; c = O.polar(a, P.HIP_R - .148, P.HIP_Z + .06); t_ = np.array([-np.sin(a), np.cos(a), 0]); parts.add(f"Pelvic seam {j+1}", "skeleton", "cartilage", sweep(np.array([c - t_*.0085, c, c + t_*.0085]), np.array([.051, .055, .051]), 16), "seam")
        # labrum: rubbery lip that deepens the socket and seals it
        w = np.arange(33)*TAU/32; e1 = np.cross(ax, [0, 1., 0]); q = h - ax*.020 + .1495*(np.cos(w)[:, None]*e1 + np.sin(w)[:, None]*np.array([0, 1., 0])); parts.add(f"Hip labrum {j+1}", "skeleton", "cartilage", (sweep(q, .0105, 8)[0] @ M.T, sweep(q, .0105, 8)[1]), "labrum")
        q = sweep(np.array([h - ax*.136, h - ax*.120, h - ax*.098]), np.array([.013, .010, .012]), 8); parts.add(f"Hip round ligament {j+1}", "skeleton", "tendon", (q[0] @ M.T, q[1]), "round_ligament")
        c0 = O.column_axis(j, 3.36); e = R[f"ilium{j}"][0][-1]
        for s in (-1, 1):
            t_ = np.array([-np.sin(P.ANG[j]), np.cos(P.ANG[j]), 0]); parts.add(f"Sacroiliac ligament {j+1} {'left' if s < 0 else 'right'}", "skeleton", "tendon", sweep(np.array([e + s*.062*t_ - [0, 0, .14], c0 + s*.074*t_ - [0, 0, .035], c0 + s*.078*t_ + [0, 0, .045]]), np.array([.011, .012, .009]), 7), "sacroiliac")


def femur(parts, ts):
    """Ball head, neck, trochanters and a hollow shaft. One rigid lever for the hip muscles."""
    G = "limb"; h = P.limb_center(0.); te = ts[FUSED]; t = np.linspace(0, te, 12); c = P.limb_center(t); d, n, b = P.limb_frame(t); s = limb_scale(t); L = lambda i, a, r: P.limb_point(np.array([i]), np.deg2rad(a), r)[0]
    e = c[-1] + d[-1]*(.0104 - CR)
    def f(p):
        g = np.linalg.norm(p - h, axis=-1) - .1265
        sh = c.copy(); sh[-1] = c[-1]; w = np.interp(np.linspace(0, 1, 12), [0, .12, .22, .34, .60, .86, 1], [.095, .080, .078, .092, .083, .096, .112]); g = smin(g, line_field(p, sh, w), .022)
        for a in (-46, -16, 16, 46):                       # crest for the four levator heads
            g = smin(g, cap(p, L(.095, a*.8, .072), L(.176, a*.85, .098), .036, .026), .045)
        for a in (90, -90):
            g = smin(g, cap(p, L(.085, a, .070), L(.125, a*1.12, .108), .034, .020), .022)
        g = smin(g, cap(p, L(.085, 180, .075), L(.160, 180, .112), .036, .022), .022)
        q = p - e.astype(np.float32); r = np.linalg.norm(q, axis=-1); near = np.linalg.norm(p - c[-1].astype(np.float32), axis=-1) < .20; return smax(g, np.where(near, r - CR, (p - c[-1].astype(np.float32)) @ d[-1].astype(np.float32)), .005)
    lo = np.minimum(h, c[-1]) - .19; hi = np.maximum(h, c[-1]) + .19; parts.add("Femur", "skeleton", "bone", solid(f, lo, hi, .0125, target=5000), "femur", group=G)
    m = np.linspace(.055, te*.93, 9); parts.add("Femur marrow", "skeleton", "marrow", sweep(P.limb_center(m), np.array([.012, .038, .050, .056, .056, .056, .058, .056, .030]), 10), "marrow", group=G)
    q = np.arange(25)*TAU/24; parts.add("Hip capsule", "skeleton", "tendon", loft_shell([(h - d[0]*.03, .184), (h + d[0]*.03, .172), (h + d[0]*.088, .110)], n[0], b[0], .004), "hip_capsule", group=G)
    parts.add("Femur head cartilage", "skeleton", "cartilage", dome(h, -d[0], .1267, .1282, 1.45), "joint", group=G)


def loft_shell(rings, n, b, t, k=26):
    a = np.arange(k)*TAU/k; q = lambda o: np.stack([c + (r-o)*(np.cos(a)[:, None]*n + np.sin(a)[:, None]*b) for c, r in rings]); v1, f1 = loft(q(0), caps=False); v2, f2 = loft(q(t), caps=False); m = len(v1); i = np.arange(k); j = (i+1) % k; o = (len(rings)-1)*k
    return orient(np.vstack((v1, v2)), np.vstack((f1, f2[:, ::-1]+m, np.stack((i, m+i, m+j), 1), np.stack((i, m+j, j), 1), np.stack((o+i, m+o+j, m+o+i), 1), np.stack((o+i, o+j, m+o+j), 1))))


def dome(c, ax, r0, r1, ang, k=22, m=8):
    ax = unit(ax); e = unit(np.cross(ax, [0, 1., 0] if abs(ax[1]) < .8 else [1., 0, 0])); w = np.cross(ax, e); a = np.arange(k)*TAU/k; th = np.linspace(.03, ang, m)
    q = lambda r, ts: [c + r*(np.cos(t)*ax + np.sin(t)*(np.cos(a)[:, None]*e + np.sin(a)[:, None]*w)) for t in ts]; v, f = loft(np.stack(q(r1, th) + q(r0, th[::-1]))); return orient(v, f)


CR = .150                                                  # curvature of the leg joints


def limb_ossicle(L):
    """Canonical limb vertebra: hollow cup below, round condyle above, keels and grooves. r = .118."""
    B = .118; hL = L/2
    def f(p):
        x, y, z = np.moveaxis(p, -1, 0); r = np.hypot(x, y); w = .076 + .038*np.clip(np.abs(z)/(.88*hL), 0, 1)**2.0
        g = np.maximum(r - w, np.abs(z) - .88*hL)
        cr = .150; g = smin(g, np.maximum(np.sqrt(r*r + (z - (.88*hL + .018 - cr))**2) - cr, np.maximum(r - .1115, .5*hL - z)), .006)      # condyle, distal
        g = smax(g, cr + .003 - np.sqrt(r*r + (z - (-.88*hL + .021 - cr))**2), .004)                                                      # matching cup, proximal
        for s in (-1, 1):
            g = smin(g, cap(p, (-.068, s*.022, -.25*hL), (-.112, s*.016, .20*hL), .020, .012), .014)     # inner keel pair guides the stays
            g = smin(g, cap(p, (0, s*.070, 0), (.010, s*.108, .10*hL), .020, .011), .014)                # side processes shelter nerve and artery
        g = smin(g, cap(p, (.070, 0, -.2*hL), (.113, 0, .15*hL), .018, .010), .014)                      # outer crest
        return g
    return solid(f, (-.135, -.135, -hL*1.02), (.135, .135, hL*1.10), .0092, target=1500)


def limb_bones(parts):
    G = "limb"; ts = np.linspace(.050, .985, NSEG + 1); femur(parts, ts); gaps = []; L0 = 3.02/NSEG; V = limb_ossicle(L0); PAD = dome((0, 0, .0104 - CR), (0, 0, 1.), CR + .0014, CR + .0166, .84)
    for k in range(FUSED, NSEG):
        a, c = P.limb_center(ts[k]), P.limb_center(ts[k+1]); u = unit(c-a); L = np.linalg.norm(c-a); m = (a+c)/2; tm = (ts[k]+ts[k+1])/2; s = float(limb_scale(tm)); n = P.limb_frame(np.array([tm]))[1][0]
        v = V[0] * [s, s, L/L0]; parts.add(f"Leg bone {k-FUSED+1}", "skeleton", "bone", place((v, V[1]), m, u, n), "ossicle", group=G)
        parts.add(f"Leg bone marrow {k-FUSED+1}", "skeleton", "marrow", place((ellipsoid((0, 0, 0), (.050*s, .050*s, .32*L), 6, 10)), m, u, n), "marrow", group=G)
        z0 = a; pv, pf = PAD; parts.add(f"Joint pad {k-FUSED+1}", "skeleton", "cartilage", place((pv*[s, s, 1.], pf), z0, u, n), "joint", group=G)
        q = np.arange(25)*TAU/24; ring = P.limb_point(np.full(25, ts[k]), q, .1180); parts.add(f"Joint capsule {k-FUSED+1}", "skeleton", "tendon", sweep(ring, np.full(25, .0034*s), 5, r2=np.full(25, .021*s), up=ring - z0), "capsule", group=G); gaps.append(.12*L + .003)
    # ankle: keystone between the last leg bone and the load collar of the foot
    e = P.limb_center(ts[-1]); de = P.limb_frame(ts[-1:])[0][0]; cr = CR*float(limb_scale(ts[-1]))**2; cc = (e + de*(.0104 - cr)).astype(np.float32); O_ = np.array([P.FOOT_R, 0, 0.])
    def f(p):
        q = p - O_.astype(np.float32); r = np.hypot(q[..., 0], q[..., 1]); z = q[..., 2]; g = np.maximum(r - np.interp(z, [.192, .205, .235, .27], [.150, .118, .072, .064]), np.maximum(.1935 - z, z - (e[2] - .004))); return smax(g, cr + .0155 - np.linalg.norm(p - cc, axis=-1), .003)
    parts.add("Ankle bone", "skeleton", "bone", solid(f, O_ + [-.17, -.17, .175], O_ + [.17, .17, .29], .009, target=900), "ankle", group=G); parts.add("Ankle pad", "skeleton", "cartilage", (sweep(np.array([[0, 0, .1895], [0, 0, .193]]), .140, 20)[0] + O_, sweep(np.array([[0, 0, .1895], [0, 0, .193]]), .140, 20)[1]), "joint", group=G)
    return dict(leg_joint_gap_m=gaps)


def crown_struts(j):
    """Path of the strut that carries the braincase: from the atlas vertebra to the skull base."""
    a = O.column_axis(j, 8.63); c, r = O.CAPSULE; th = P.ANG[j]; d = np.array([np.cos(th)*r[0], np.sin(th)*r[1], 0])*.90; e = c + d + [0, 0, -.155]
    return smooth(np.array([a, a*.86 + e*.14 + [0, 0, .045], (a+e)/2 + [0, 0, .030], e]), 3)


def crown(parts, R):
    for j in range(7):
        q = resample(R[f"crown strut{j}"][0], 14); u = np.linspace(0, 1, 14); w = .027 + .016*np.abs(2*u-1)**2; parts.add(f"Crown strut {j+1}", "skeleton", "bone", sweep(q[1:-1], w[1:-1], 9, r2=w[1:-1]*.72), "crown_strut")
        for e, nm in ((0, "atlas"), (-1, "skull")): d = unit(q[e] - q[1 if e == 0 else -2]); parts.add(f"Crown strut {j+1} {nm} joint", "skeleton", "cartilage", ellipsoid(q[e] - d*.018, (.034, .034, .020), 6, 10), "crown_strut")
        a = (P.ANG[j] + P.ANG[(j+1) % 7] + (TAU if j == 6 else 0))/2     # hoop between neighbours keeps the seven struts from splaying
    q = np.array([R[f"crown strut{j}"][0][len(R[f"crown strut{j}"][0])//3] for j in range(7)]); ring = []
    for j in range(7):
        a, b = q[j], q[(j+1) % 7]; m = (a+b)/2; m = m*np.array([np.linalg.norm(a[:2])/np.linalg.norm(m[:2])]*2 + [1]); parts.add(f"Crown hoop {j+1}", "skeleton", "tendon", sweep(resample(smooth(np.array([a, m, b]), 3), 12), .0085, 7), "crown_hoop")


def trabeculae():
    """Spongy bone struts in the femur head and along the main stress lines of the neck."""
    rng = np.random.default_rng(8); h = P.limb_center(0.); P_, R_, Q_ = [], [], []; d = P.limb_frame(np.array([0.]))[0][0]; q = rng.normal(size=(900, 3)); q = h + .112*unit(q)*rng.random((900, 1))**(1/3); q = np.vstack((q, h + d*rng.uniform(.10, .30, (260, 1)) + rng.normal(0, .028, (260, 3))))
    D = np.linalg.norm(q[:, None] - q[None], axis=-1); np.fill_diagonal(D, 9)
    for i in range(len(q)):
        for k in np.argsort(D[i])[:3]:
            if k > i or i not in np.argsort(D[k])[:3]:
                n = len(P_); P_ += [q[i], q[k]]; R_ += [.0011]*2; Q_ += [-1, n]
    return np.array(P_), np.array(R_), np.array(Q_)
