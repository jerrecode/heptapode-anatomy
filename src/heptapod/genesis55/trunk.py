"""Everything inside and around the trunk, as named closed meshes."""
import numpy as np
from heptapod.genesis55 import plan as P, organs as O
from heptapod.genesis55.core import (TAU, sweep, loft, ellipsoid, merge, surface_nets, grid, smooth, resample, length,
                                      line_field, TubeMap, ell_field, smin, unit, rotz, volume, frames, laplacian, orient, largest)
from heptapod.genesis55.route import Router, Tree, bisect_tree, tidy

MID = O.MID


class Parts(list):
    """Named mesh list. group 'limb' is instanced seven times by the exporters."""
    def add(self, name, system, material, mesh, info, group="body", nested=None):
        v, f = mesh
        if len(f):
            self.append(dict(name=name, system=system, material=material, v=np.asarray(v, np.float32), f=np.asarray(f, np.int32), info=info, group=group, nested=name.endswith("contents") if nested is None else nested))


HIP = {}


def drape(R):
    """Remember the hip muscles so that the skin can lie over them."""
    HIP["map"] = TubeMap([(v[0], np.asarray(v[1]) + .030) for k, v in R.items() if k.startswith("hip ")], (-1.6, -1.6, 2.1), (1.6, 1.6, 4.3), h=.02, cap=.12)


def outer_skin(p):
    """Trunk skin blended into seven limb roots and draped over the hip muscles."""
    f = P.trunk_field(p); t = np.linspace(0, .36, 10); c = P.limb_center(t); r = P.limb_radius(t)
    a = np.arctan2(p[..., 1], p[..., 0]); j = np.round((a - P.ANG[0]) / (TAU/7)).astype(int) % 7
    ca, sa = np.cos(P.ANG[j]), np.sin(P.ANG[j])
    q = np.stack((ca*p[..., 0] + sa*p[..., 1], np.abs(-sa*p[..., 0] + ca*p[..., 1]), p[..., 2]), -1)
    f = smin(f, line_field(q.astype(np.float32), c, r), .15)
    return smin(f, np.where(p[..., 2] < 4.2, HIP["map"](p), .12), .05) if HIP else f


def ribbon(path, normal, a, b, sides=8):
    """Muscle strap: half-width a across, half-thickness b along the wall normal."""
    return sweep(path, b, 8, r2=a, up=normal, square=.38)


def wall(parts):
    p, lo, n = grid([-1.65, -1.65, 2.0], [1.65, 1.65, 10.14], .055)
    v, f = surface_nets(outer_skin(p), lo, .055, relax=1)
    keep = np.hypot(v[:, 0], v[:, 1])[f].min(1) < 1.44
    keep |= v[f][:, :, 2].min(1) > 3.3
    f = f[keep]; u, inv = np.unique(f, return_inverse=True); parts.add("Skin of the trunk", "skin", "skin", (v[u], inv.reshape(-1, 3)), "skin")
    ws = P.wall_scale
    # collagen tunic and blubber as nested shells
    for name, mat, d0, d1, info in (("Blubber", "fat", P.DEPTH[1], P.DEPTH[2], "blubber"), ("Collagen tunic", "tendon", P.DEPTH[2], P.DEPTH[3], "tunic")):
        z = np.linspace(3.36, 9.86, 40); th = np.arange(48) * TAU / 48
        sh = lambda d: P.on_wall(th[None], z[:, None], d * ws(z)[:, None])
        v1, f1 = loft(sh(d0 + .001), caps=False); v2, f2 = loft(sh(d1 - .001), caps=False); k = len(v1); i = np.arange(48); j = (i+1) % 48; o = 39*48
        rim = np.vstack((np.stack((i, k+i, k+j), 1), np.stack((i, k+j, j), 1), np.stack((o+i, k+o+j, k+o+i), 1), np.stack((o+i, o+j, k+o+j), 1)))
        parts.add(name, "skin", mat, orient(np.vstack((v1, v2)), np.vstack((f1, f2[:, ::-1] + k, rim))), info)
    # muscle layers as separate straps so that every fascicle can be picked
    D = P.DEPTH; m = lambda i: (D[i-1] + D[i]) / 2; h = lambda i: (D[i] - D[i-1]) / 2 * .92
    nl = 42
    for k in range(nl):
        th = (k + .5) * TAU / nl; z = np.linspace(3.97, 9.10, 32); s = ws(z)
        q = P.on_wall(th, z, m(4) * s); nrm = q - P.on_wall(th, z, m(4)*s + .01)
        w = np.linalg.norm(P.on_wall(th + .01, z, m(4)*s) - P.on_wall(th - .01, z, m(4)*s), axis=1) / .02 * TAU / nl / 2 * .94
        e = np.clip(np.minimum(z - z[0], z[-1] - z) / .18, .25, 1)
        parts.add(f"Longitudinal wall muscle {k+1}", "wall muscle", "muscle", ribbon(q, nrm, w*e, h(4)*s*e), "wall_long")
    zs = np.linspace(4.01, 9.05, 42); dz = (zs[1] - zs[0]) / 2 * .93
    for k, z in enumerate(zs):
        th = np.linspace(0, TAU, 73); q = P.on_wall(th, z, m(5) * ws(z)); nrm = q - P.on_wall(th, z, m(5)*ws(z) + .01)
        parts.add(f"Circular wall muscle {k+1}", "wall muscle", "muscle dark", ribbon(q, nrm, np.full(73, dz), np.full(73, h(5)*ws(z)), 6), "wall_circ")
    for s in (-1, 1):
        for k in range(21):
            z = np.linspace(4.02, 8.95, 44); th = k*TAU/21 + s * 1.15 * (z - z[0]) / 2.6; sc = ws(z); off = .24 if s < 0 else -.24
            d = (m(6) + off * 2*h(6)) * sc; q = P.on_wall(th, z, d); nrm = q - P.on_wall(th, z, d + .01)
            r = (P.rx(z) + P.ry(z)) / 2 - d
            parts.add(f"Oblique wall muscle {'right' if s > 0 else 'left'}-handed {k+1}", "wall muscle", "muscle light", ribbon(q, nrm, r*TAU/21/2*.62, h(6)*.44*sc, 6), "wall_obl")


def ossicle(c, u, r, half, sides=12):
    """Waisted vertebra-like body with raised rims."""
    prof = [(-1, .80), (-.94, .98), (-.72, 1.0), (-.35, .80), (0, .74), (.35, .80), (.72, 1.0), (.94, .98), (1, .80)]
    p = np.array([c + u*half*a for a, _ in prof]); return sweep(p, np.array([r*b for _, b in prof]), sides)


def skeleton(parts, R):
    for j in range(7):
        z = O.Z_COL
        for k, zz in enumerate(z):
            c = O.column_axis(j, zz); u = unit(O.column_axis(j, zz + .02) - O.column_axis(j, zz - .02)); r = .060 - .012 * (zz - z[0]) / (z[-1] - z[0])
            H = (z[1] - z[0]) / 2
            body = [ossicle(c, u, r, H * .84)]
            out = unit(P.on_wall(O.wall_angle(P.ANG[j], zz), zz, .05) - c); t = np.cross(u, out)
            for s in (-1, 1):       # transverse processes give the retractors and rib hoops their lever
                body.append(sweep(np.array([c + s*.7*r*t, c + s*(r + .045)*t + .012*out]), np.array([.017, .009]), 6))
            parts.add(f"Column {j+1} ossicle {k+1}", "skeleton", "bone", merge(body), "column")
            parts.add(f"Column {j+1} marrow {k+1}", "skeleton", "marrow", ellipsoid(c, (.45*r, .45*r, .55*H), 6, 8), "marrow")
            if k + 1 < len(z):
                parts.add(f"Column {j+1} disc {k+1}", "skeleton", "cartilage", sweep(np.array([c + u*H*.85, c + u*H, c + u*H*1.15]), np.array([.86*r, .97*r, .86*r]), 12), "disc")
    # rib hoops: springy cartilage arcs between neighbouring columns, only where the chest breathes
    for k, zz in enumerate(O.Z_COL[7:19]):
        for j in range(7):
            a = np.linspace(P.ANG[j] + .105, P.ANG[j] + TAU/7 - .105, 13); th = O.wall_angle(a, zz)
            q = P.on_wall(th, zz + .045*np.sin(np.pi*np.linspace(0, 1, 13)), P.WALL*P.wall_scale(zz) - .006)
            parts.add(f"Rib arc {k+1}.{j+1}", "skeleton", "cartilage", sweep(q, .0125, 6), "rib")
    for j in range(7):
        M = rotz(P.ANG[j]); h = np.array([P.HIP_R, 0, P.HIP_Z]); ax = P.limb_frame(np.array([0.]))[0][0]
        # socket: a thick spherical bowl opening along the limb axis
        th = np.linspace(.02, np.deg2rad(82), 9); ph = np.arange(20) * TAU / 20; e1 = np.cross(ax, [0, 1., 0]); e2 = np.array([0, 1., 0])
        def bowl(r, th=th):
            return np.stack([h + r*(-np.cos(t)*ax + np.sin(t)*(np.cos(ph)[:, None]*e1 + np.sin(ph)[:, None]*e2)) for t in th])
        rings = np.concatenate((bowl(.178), bowl(.140)[::-1])); parts.add(f"Hip socket {j+1}", "skeleton", "bone", orient(*map(lambda x: x, (loft(rings)[0] @ M.T, loft(rings)[1]))), "hip")
        rings = np.concatenate((bowl(.1385), bowl(.1285)[::-1])); v, f = loft(rings); parts.add(f"Hip socket cartilage {j+1}", "skeleton", "cartilage", orient(v @ M.T, f), "hip_cartilage")
        for nm, key in (("Pelvic girdle strut", "girdle"), ("Iliac strut", "ilium")):
            q, r, _ = R[f"{key}{j}"]
            if key == "girdle":
                q = resample(q, 17)[3:-3]
                rr = r * (.80 + .2*np.linspace(-1, 1, len(q))**2)
            else:
                q = resample(q, 12); rr = np.full(12, r*.92)
            parts.add(f"{nm} {j+1}", "skeleton", "bone", sweep(q, rr, 12), "girdle")
    # braincase: closed shell with a foramen below
    c, r = O.CAPSULE; T = O.CAP_T; th = np.linspace(.42, np.pi - .02, 18); ph = np.arange(32) * TAU / 32
    sh = lambda k: np.stack([np.stack((np.sin(t)*np.cos(ph)*(r[0]+k), np.sin(t)*np.sin(ph)*(r[1]+k), np.full(32, -np.cos(t)*(r[2]+k))), 1) + c for t in th])
    v, f = loft(np.concatenate((sh(T), sh(.001)[::-1])), caps=False); k = np.arange(32); o = (2*len(th)-1)*32
    f = np.vstack((f, np.stack((k, (k+1) % 32, o + (k+1) % 32), 1), np.stack((k, o + (k+1) % 32, o + k), 1)))
    parts.add("Braincase", "skeleton", "cartilage", orient(v, f), "braincase")


def deep_muscle(parts, R):
    for name, v in R.items():
        if not isinstance(v, tuple) or v[2] != "muscle":
            continue
        q, r, _ = v; n = 15; s = np.linspace(0, len(q)-1, n); i = np.arange(len(q)); q2 = np.stack([np.interp(s, i, q[:, a]) for a in range(3)], 1); r2 = np.interp(s, i, np.broadcast_to(r, (len(q),)))
        kind = name.split(".")[0].rstrip("0123456789"); j = int(name.split(".")[0][len(kind):]); side = f"head {int(name.split('.')[1]) + 1}" if "levator" in name else "left" if name.endswith("-1") else "right"
        label = {"retractor": "Axial retractor", "hip levator": "Hip levator", "hip depressor": "Hip depressor", "hip rotator": "Hip rotator"}[kind]
        t, nn, bb = frames(q2)       # five fascicles, twisted slightly, filling the belly
        for k in range(5):
            a = k*TAU/5 + np.linspace(0, .9, n); c = q2 + .54*r2[:, None]*(np.cos(a)[:, None]*nn + np.sin(a)[:, None]*bb)
            parts.add(f"{label} {j+1} {side}, fascicle {k+1}", "deep muscle", ["muscle", "muscle light", "muscle dark"][k % 3], sweep(c,   .43*r2, 6), kind.replace(" ", "_"))
        for e, sgn in ((0, -1), (-1, 1)):
            d = unit(q2[e] - q2[e - sgn*2 if e == 0 else -3]); parts.add(f"{label} {j+1} {side} tendon {'origin' if e == 0 else 'insertion'}", "deep muscle", "tendon", sweep(np.array([q2[e] - d*.05, q2[e] + d*.012]), np.array([r2[e]*1.05, r2[e]*.8]), 8), "tendon")


def grown(parts, K, extra, report):
    """Mesh every packed organ; hollow ones also get their contents."""
    info = lambda n: n.rstrip("0123456789").strip().removesuffix(" L").removesuffix(" R").replace(" ", "_")
    for i, o in enumerate(K.O):
        if o["name"] == "intestine":
            continue
        lo, hi = K.bbox(i); L = float(np.prod(hi - lo))**(1/3); h = max(.0115, min(.040, L / 17))
        if o["volume"] < .0025: h = .0085
        p, lo2, n = grid(lo - 2*h, hi + 2*h, h); f = K.field(i, p, extra)
        # keep the largest connected piece only
        f = largest(f)
        v, t = surface_nets(f, lo2, h, relax=3 if "sac" in o["name"] else 1); vol = volume(v, t); rec = dict(target_L=o["volume"]*1e3, mesh_L=vol*1e3)
        if not o["lumen"]:
            parts.add(title(o["name"]), o["system"], o["material"], (v, t), info(o["name"]))
        else:                                # hollow organs are real shells: outer face plus inner face
            w = o["wall"]; want = o.get("lumen_volume")
            if want:                         # heart chambers: thickness follows from cavity volume
                a, b = .003, .20
                for _ in range(22):
                    m = (a+b)/2; q = float(np.clip(.5 - (f + m)/h, 0, 1).sum()) * h**3
                    a, b = (m, b) if q > want else (a, m)
                w = (a+b)/2
            q = np.clip(.5 - (f + w)/h, 0, 1).sum() * h**3; rec.update(lumen_L=float(q*1e3), wall_m=float(w))
            v2, t2 = surface_nets(f + w, lo2, h, relax=3 if "sac" in o["name"] else 1)
            parts.add(title(o["name"]), o["system"], o["material"], (np.vstack((v, v2)), np.vstack((t, t2[:, ::-1] + len(v)))), info(o["name"]))
            if o["lumen"] != "gas":
                c = v2.mean(0); parts.add(title(o["name"]) + " contents", o["system"], o["lumen"], (c + (v2 - c)*.996, t2), info(o["name"]), nested=False)
        report[o["name"]] = rec


def title(n):
    n = n[0].upper() + n[1:]
    return n.replace(" L", ", left") if n.endswith(" L") else n.replace(" R", ", right") if n.endswith(" R") else n


def tube_pair(parts, name, system, wall_mat, lumen_mat, path, r, wall, info, sides=10):
    parts.add(name, system, wall_mat, sweep(path, r, sides), info)
    if lumen_mat:
        parts.add(name + " contents", system, lumen_mat, sweep(path, np.asarray(r) - wall, sides), info)


def gut(parts, path, b, R, report):
    L = length(path); report["intestine"] = dict(length_m=L, need_m=b["L_int"], lumen_L=float(np.pi*b["r_int"]**2*L*1e3))
    q = resample(path, int(L / .030)); s = np.arange(len(q)); r = b["r_int_out"] * (1 - .035 + .035*np.cos(s*TAU/5))
    # three regions with different jobs
    cut = [0, int(.12*len(q)), int(.62*len(q)), len(q)]
    for nm, a, z in zip(("Duodenum", "Jejunal loops", "Ileal loops"), cut[:-1], cut[1:]):
        seg = slice(max(a-1, 0), z); parts.add(nm, "digestive", {"Duodenum": "digestive wall", "Jejunal loops": "mucosa", "Ileal loops": "gut pale"}[nm], sweep(q[seg], r[seg], 9), "intestine")
    # colon with haustra, rectum, throat
    q = resample(R["colon"][0], 190); s = np.arange(190); r = b["r_col_out"] * (.93 + .07*np.abs(np.sin(s*np.pi/9.5))**.6)
    parts.add("Colon", "digestive", "colon", sweep(q, r, 16), "colon"); parts.add("Colon contents", "digestive", "digestive contents", sweep(q, r - .010, 12), "colon")
    for k in range(3):
        t, n, bb = frames(q); a = k*TAU/3; parts.add(f"Colon taenia {k+1}", "digestive", "muscle light", sweep(q + (r - .001)[:, None]*(np.cos(a)*n + np.sin(a)*bb), .005, 5), "colon")
    report["colon"] = dict(length_m=length(q), lumen_L=float(np.pi*(b["r_col"]*.98)**2*length(q)*1e3))
    tube_pair(parts, "Rectum", "digestive", "colon", "digestive contents", resample(R["rectum"][0], 24), np.linspace(.055, .046, 24), .012, "colon", 14)
    tube_pair(parts, "Esophagus", "digestive", "digestive wall", "digestive contents", resample(R["esophagus"][0], 60), .049, .016, "esophagus", 14)
    e = R["esophagus"][0]; e = resample(e, 60)
    for k in range(18):
        c = e[4 + k*3]; t = unit(e[5+k*3] - e[3+k*3]); parts.add(f"Esophageal muscle ring {k+1}", "digestive", "muscle", sweep(np.array([c - t*.012, c, c + t*.012]), np.array([.0485, .0515, .0485]), 14), "esophagus")


def mouth(parts):
    c = np.array([0, 0, 2.40]); a = np.linspace(0, TAU, 33)
    for k, (r, z, w) in enumerate(((.150, 2.372, .022), (.118, 2.392, .018))):
        parts.add(f"Lip ring {k+1}", "digestive", "mucosa", sweep(np.stack((r*np.cos(a), r*np.sin(a), np.full(33, z)), 1), w, 8), "mouth")
    # seven-part jaw: hard wedges that close like an iris, each driven from the buccal mass
    for j in range(7):
        M = rotz(P.ANG[j]); w = .042
        ring = lambda r, z, s: np.array([[r, -w*s, z-.010], [r, w*s, z-.010], [r, w*s*.7, z+.012], [r, -w*s*.7, z+.012]])
        rings = np.stack((ring(.112, 2.475, 1.0), ring(.085, 2.465, .8), ring(.055, 2.448, .5), ring(.022, 2.425, .12))); v, f = loft(rings)
        parts.add(f"Jaw plate {j+1}", "digestive", "tooth", orient(v @ M.T, f), "jaw")
    q = smooth(np.array([[0, .07, 2.60], [0, .02, 2.62], [0, -.03, 2.57], [0, -.05, 2.50]]), 3); parts.add("Rasping tongue", "digestive", "muscle light", sweep(q, np.linspace(.040, .018, len(q)), 10), "tongue")
    for k in range(9):
        i = int((k+1) * (len(q)-1) / 10); parts.add(f"Tongue tooth row {k+1}", "digestive", "tooth", merge([ellipsoid(q[i] + [x, -.02, .012], (.005, .006, .010), 4, 6) for x in (-.018, 0, .018)]), "tongue")


def crown(parts, b, report):
    """Brain, eyes, ears, chemical and heat senses. The senses now sit at the surface."""
    c, r = O.CAPSULE; seeds = []
    add = lambda n, v, p, rr, k: seeds.append((n, v, np.asarray(p, float), np.asarray(rr, float), k))
    V = b["brain_kg"] / 1040
    add("Integrative core", .34*V, c + [0, 0, .02], (.12, .11, .15), "brain_core")
    for s in (-1, 1):
        add(f"Vertical lobe, {'left' if s < 0 else 'right'}", .13*V, c + [s*.06, 0, .19], (.07, .10, .07), "brain_vertical")
        add(f"Balance lobe, {'left' if s < 0 else 'right'}", .03*V, c + [s*.13, .10, -.12], (.05, .05, .06), "brain_balance")
    add("Autonomic lobe", .06*V, c + [0, .06, -.21], (.08, .06, .05), "brain_auto")
    for j in range(7):
        a = P.ANG[j]; add(f"Optic lobe {j+1}", .024*V, c + O.polar(a, .17, .06) * [1, .85, 1], (.05, .05, .06), "brain_optic")
        add(f"Limb motor lobe {j+1}", .016*V, c + O.polar(a, .14, -.13) * [1, .85, 1], (.04, .04, .05), "brain_motor")
    h = .0095; p, lo, n = grid(c - r - .02, c + r + .02, h); cap = ell_field(p, c, r) + .010
    F = np.stack([ell_field(p, q, rr) for _, _, q, rr, _ in seeds]); w = np.zeros(len(seeds)); T = np.array([s[1] for s in seeds])
    ins = cap < 0; G = F[:, ins]
    for _ in range(160):
        g = G - w[:, None]; i = g.argmin(0); m = g.min(0) < 0; v = np.bincount(i[m], minlength=len(seeds)) * h**3
        w += np.clip(.3 * (T - v) / (4.84*np.maximum(v, T*.3)**(2/3)), -.01, .01)
    vol = 0
    for k, (nm, _, q, rr, info) in enumerate(seeds):
        g = F[k] - w[k]; oth = np.min(np.delete(F, k, 0) - np.delete(w, k)[:, None, None, None], 0)
        # shallow folds enlarge the cortex without changing its volume much
        fold = .0035 * np.sin(p[..., 0]*150) * np.sin(p[..., 1]*140 + 1) * np.sin(p[..., 2]*130) if info in ("brain_core", "brain_vertical") else 0
        f = O.smax(O.smax(g + fold, (g - oth + .004)/2, .004), cap, .006); v, t = surface_nets(f, lo, h, relax=1); vol += volume(v, t)
        parts.add(nm, "nervous", "brain", (v, t), info)
    report["brain"] = dict(target_L=V*1e3, mesh_L=vol*1e3)
    eyes = []
    for j in range(7):
        a = P.ANG[j]; z = 9.06; s = P.on_wall(O.wall_angle(a, z), z); u = unit(s - P.on_wall(O.wall_angle(a, z), z, .05)); e = s - u*.052
        B = np.stack((np.cross([0, 0, 1.], u), np.cross(u, np.cross([0, 0, 1.], u)), u), 1); B[:, 0] /= np.linalg.norm(B[:, 0]); B[:, 1] = np.cross(u, B[:, 0])
        rl = .026; back = .0555; off = 2.55*rl - back            # Matthiessen lens: image forms 2.55 lens radii behind the centre
        def cup(r0, th0, th1, r1=None):
            th = np.linspace(th0, th1, 9); ph = np.arange(20)*TAU/20; q = lambda rr, ts: np.stack([np.stack((np.sin(t)*np.cos(ph)*rr, np.sin(t)*np.sin(ph)*rr, np.full(20, np.cos(t)*rr)), 1) for t in ts])
            rg = np.concatenate((q(r0, th), q(r1, th[::-1]))); v, f = loft(rg, caps=False); k = np.arange(20); o = (len(rg)-1)*20
            f = np.vstack((f, np.stack((k, (k+1) % 20, o+(k+1) % 20), 1), np.stack((k, o+(k+1) % 20, o+k), 1))); return orient(v @ B.T + e, f)
        n = f"Eye {j+1}"
        parts.add(n + " sclera", "sensory", "cartilage", cup(.062, .62, np.pi - .10, .0585), "eye")
        parts.add(n + " retina", "sensory", "retina", cup(.0580, 1.25, np.pi - .12, .0555), "retina")
        parts.add(n + " iris", "sensory", "pigment", cup(.0540, .30, .66, .0505), "iris")
        parts.add(n + " cornea", "sensory", "lens", cup(.0625, .02, .62, .0605), "cornea")
        parts.add(n + " lens", "sensory", "lens", ellipsoid(e + u*off, (rl,)*3, 10, 16), "lens")
        for k in range(6):
            q = k*TAU/6; d = B @ np.array([np.cos(q), np.sin(q), 0]); parts.add(f"{n} muscle {k+1}", "sensory", "muscle", sweep(np.array([e + d*.0665 + u*.01, e + d*.066 - u*.04, e + d*.035 - u*.105]), np.array([.004, .008, .003]), 6), "eye_muscle")
        back_pt = e - u*.062; tgt = c + O.polar(a, .205, .05) * [1, .85, 1]; cap_out = c + unit(tgt - c)*(np.linalg.norm(tgt - c) + .09)
        parts.add(f"Optic nerve {j+1}", "nervous", "nerve", sweep(smooth(np.array([back_pt, back_pt - u*.06, cap_out, tgt]), 2), .009, 8), "optic_nerve")
        eyes.append(dict(depth_of_front_m=float(-P.trunk_field((e + u*.0625)[None])[0]), focal_error_m=float(abs(2.55*rl - (off + back)))))
        # ears between the eyes: drum at the skin, lever ossicle, fluid chamber with hair-cell strip
        a = MID[j]; z = 8.98; s = P.on_wall(O.wall_angle(a, z), z); u = unit(s - P.on_wall(O.wall_angle(a, z), z, .05)); t = unit(np.cross([0, 0, 1.], u)); n = f"Ear {j+1}"
        parts.add(n + " drum", "sensory", "membrane", sweep(np.array([s - u*.006, s - u*.009]), .034, 18), "ear")
        parts.add(n + " lever ossicle", "sensory", "bone", merge([sweep(np.array([s - u*.010, s - u*.034, s - u*.050 + t*.004]), np.array([.0035, .005, .0035]), 6), ellipsoid(s - u*.054 + t*.004, (.009, .009, .009), 5, 8)]), "ear")
        g = np.linspace(0, 2.4*TAU, 60); rr = np.linspace(.026, .009, 60); q = (s - u*.095)[None] + (rr*np.cos(g))[:, None]*t + (rr*np.sin(g))[:, None]*np.cross(u, t) - (np.linspace(-.020, .020, 60))[:, None]*u
        parts.add(n + " fluid coil", "sensory", "sensory fluid", sweep(q, np.linspace(.0085, .0045, 60), 7), "ear")
        q2 = c + unit(q[-1] - c) * .24; parts.add(f"Auditory nerve {j+1}", "nervous", "nerve", sweep(smooth(np.array([q[-1], (q[-1]*.5 + q2*.5) + [0, 0, .01], q2]), 1), .0045, 6), "auditory_nerve")
        for k, (dz, nm, key) in enumerate(((.24, "Smell pit", "smell"), (.40, "Pheromone pit", "smell"), (.54, "Heat pit", "heat"))):
            zz = 9.00 + dz; s2 = P.on_wall(O.wall_angle(P.ANG[j], zz), zz); u2 = unit(s2 - P.on_wall(O.wall_angle(P.ANG[j], zz), zz, .03))
            parts.add(f"{nm} {j+1}", "sensory", "retina" if key == "heat" else "mucosa", merge([sweep(np.array([s2 - u2*.004, s2 - u2*.022, s2 - u2*.034]), np.array([.009, .018, .010]), 9), ellipsoid(s2 - u2*.040, (.014,)*3, 5, 8)]), key)
    report["eyes"] = eyes
    # gravity organs and pituitary-like gland inside the case
    for s in (-1, 1):
        q = c + [s*.17, .13, -.19]; parts.add(f"Statocyst {'left' if s < 0 else 'right'}", "sensory", "sensory fluid", ellipsoid(q, (.020, .020, .020), 7, 10), "statocyst"); parts.add(f"Statolith {'left' if s < 0 else 'right'}", "sensory", "bone", ellipsoid(q - [0, 0, .010], (.007, .007, .005), 5, 8), "statocyst")
    parts.add("Neurohormonal gland", "endocrine", "gland", ellipsoid(c + [0, -.02, -.280], (.016, .013, .010), 6, 9), "neurogland")


def larynx(parts, R, K, AIR):
    """Two oscillator pairs in the trachea; air leaves through paired front openings."""
    x0, y0 = 0., -.02; z0, z1 = 7.62, 8.30
    tr = np.array([[x0, y0, z] for z in np.linspace(z0, z1, 24)])
    parts.add("Trachea", "vocal", "airway wall", sweep(tr, .056, 18), "trachea"); parts.add("Trachea air", "vocal", "gas", sweep(tr, .049, 14), "air")
    a = np.linspace(.35, TAU - .35, 25) + np.pi/2
    for k in range(10):
        z = 7.66 + k*.064
        if abs(z - 7.86) < .03 or abs(z - 8.05) < .03: continue
        parts.add(f"Tracheal ring {k+1}", "vocal", "cartilage", sweep(np.stack((x0 + .057*np.cos(a), y0 + .057*np.sin(a), np.full(25, z)), 1), .005, 6), "trachea")
    for k, (z, th) in enumerate(((7.86, .010), (8.05, .006))):
        for s in (-1, 1):
            g = np.array([[s*.044, 0, 0], [s*.020, 0, .010], [s*.0035, 0, .003], [s*.020, 0, -.014]])
            rings = np.stack([g*[1, 0, 1] * [1, 1, th/.008] + [x0, y0 + y, z] for y in np.linspace(-.036, .036, 9)]); v, f = loft(rings)
            parts.add(f"Vocal fold {'lower' if k == 0 else 'upper'} {'left' if s < 0 else 'right'}", "vocal", "vocal membrane", orient(v, f), "folds")


def heart_details(parts, H):
    for nm, c, r, info in H:
        a = np.linspace(0, TAU, 25)
        parts.add(nm + " ring", "heart", "tendon", sweep(c[0] + r*(np.cos(a)[:, None]*c[1] + np.sin(a)[:, None]*c[2]), .0045, 6), "valve")
        ax = np.cross(c[1], c[2])
        for k in range(3):
            w = np.linspace(k*TAU/3 + .06, (k+1)*TAU/3 - .06, 9); rim = c[0] + r*.97*(np.cos(w)[:, None]*c[1] + np.sin(w)[:, None]*c[2]); tip = c[0] + ax*r*.55
            m = (rim + tip)/2 - ax*r*.12; n = len(w); v = np.vstack((rim, m, tip[None])); f = []
            for i in range(n-1):
                f += [[i, i+1, n+i+1], [i, n+i+1, n+i], [n+i, n+i+1, 2*n]]
            f = np.array(f); v = np.vstack((v, v + ax*.0025)); parts.add(f"{nm} cusp {k+1}", "heart", "valve", (v, np.vstack((f, f[:, ::-1] + 2*n + 1))), "valve")
