"""Every fine branch, layered tube and valve, attached to the packed and routed body."""
import heapq
import re
import numpy as np
from heptapod.anatomy import foot43
from heptapod.anatomy.digit44 import Digit
from heptapod.anatomy.fibers46 import tracks
from heptapod.genesis55 import plan as P, organs as O, trunk as T, limb as L
from heptapod.genesis55.build import pretty, INFO as ROUTE_INFO, SYS
from heptapod.genesis55.core import TAU, resample, smooth, unit, rotz, length, sweep, frames, TubeMap, ellipsoid, line_field
from heptapod.genesis56 import trees as F, bones, tubes as W, lungs as U
from heptapod.genesis56.valves import Valves, on_path

DROP = {"column", "marrow", "disc", "rib", "hip", "hip_cartilage", "girdle", "ossicle", "joint", "capsule", "vein_valve", "inner_tree", "parabronchi", "coronary", "wall_vessel", "segment_nerve", "segment_artery", "aorta", "carotid", "cava", "pelvic_ring",
        "limb_artery", "limb_vein", "limb_cord", "ink_duct", "hydraulic_line", "lymph", "esophagus", "colon", "intestine", "pylorus", "airway", "voice_feed", "ink_main", "ureter", "urethra", "gonoduct", "bile", "trachea", "air", "voice_outlet",
        "organ_artery", "organ_vein", "portal", "pulm_artery", "pulm_vein", "balance_line", "radial_vessel"}
KEEP = ("Limb nerve cord", "Limb nerve root")
KIND = {"Artery": "artery", "Radial artery root": "artery", "Vein": "vein", "Portal vein": "vein", "Radial vein root": "vein", "Pulmonary artery": "artery", "Pulmonary vein": "vein", "Ureter": "urinary", "Urethra": "urinary", "Gonoduct": "urinary", "Bile duct": "urinary", "Hepatic duct": "urinary",
        "Ink supply": "ink", "Ink main": "ink", "Ink leg link": "ink", "Mucus duct": "ink", "Voice feed": "airway", "Bubble pipe": "airway", "Flute pipe": "airway", "Lymph trunk": "lymph", "Hydraulic balance line": "fluid"}
FLUID = {"arterial": "oxygenated blood", "pulmonary vein": "oxygenated blood", "venous": "deoxygenated blood", "portal": "deoxygenated blood", "pulmonary artery": "deoxygenated blood", "ink": "ink", "hydraulic": "hydraulic fluid", "excretory": "urine", "digestive": "bile", "reproductive": None, "vocal": None, "immune": "lymph fluid"}
kPa = 1e3


class Body:
    def __init__(self, m, log):
        self.m, self.log = m, log; self.K, self.R, self.b, self.own = m["K"], m["R"], m["b"], m["own"]; old = m["parts"]; self.P = T.Parts(p for p in old if p["info"] not in DROP or p["name"].startswith(KEEP)); self.F = F.Forest(); self.V = Valves(self.P, self.F)
        self.names = [o["name"] for o in self.K.O]; self.ends = {}; self.edges = {}; taps = {"arterial": [], "venous": [], "nervous": []}
        for t in m["trees"]:
            for e in t.edges:
                p, r = e["final"]; self.ends[(t.name, e["target"])] = (p[0], float(r[0])); self.edges[(t.name, e["target"])] = (p, r, t)
                s = {"pulmonary vein": None, "pulmonary artery": None, "portal": None}.get(t.system, t.system)
                if s in taps: taps[s].append((p, r))
        for k, v in self.R.items():
            if isinstance(v, tuple) and v[2] in taps and not k.startswith("limb hyd"): taps[v[2]].append((resample(v[0], max(8, int(length(v[0])/.03))), np.full(max(8, int(length(v[0])/.03)), np.min(v[1]))))
        self.taps = {k: (np.vstack([p for p, _ in v]), np.concatenate([np.broadcast_to(r, (len(p),)) for p, r in v])) for k, v in taps.items()}; self.seed = 0

    def cloud(self, name, n, lo=None, hi=None):
        """Random points of an organ with field between lo and hi (negative inside)."""
        i = self.names.index(name); o = self.own[name]; a, c = o.min(0) - .04, o.max(0) + .04; rng = np.random.default_rng(i + 7); out = []; got = 0
        for _ in range(24):
            q = rng.uniform(a, c, (max(6000, 3*n), 3)).astype(np.float32); f = self.K.field(i, q[:, None], self.m["extra"])[:, 0]; q = q[(f < (-.003 if hi is None else hi)) & (f > (-9 if lo is None else lo))]; out.append(q); got += len(q)
            if got >= n: break
        return np.vstack(out)[:n].astype(float)

    def tap(self, kind, cloud, r):
        """Nearest vessel or nerve of a kind: root on it, plus the entry point of the organ."""
        X, Rr = self.taps[kind]; c = cloud.mean(0); i = np.argsort(np.linalg.norm(X - c, axis=1))[:60]; q = cloud[F.nearest(X[i], cloud)]; k = np.linalg.norm(X[i]-q, axis=1).argmin(); return X[i][k], min(r, .6*float(Rr[i][k])), q[k]

    def branch(self, name, system, mat, info, cloud, root, r, levels, shell=False, stem=None, **kw):
        self.seed += 1; t = F.grow(cloud, root, r, levels, seed=self.seed, stem=stem, **kw)
        if shell: t = F.snap(t, cloud)
        self.F.add(name, system, mat, info, t); return t


def organs(B):
    """Arteries, veins and nerves inside every organ; ducts and secreting ends in the glands."""
    solid = {"liver R": 10, "liver L": 10, "spleen": 9, "kidney R": 9, "kidney L": 9, "pancreas": 8, "gonad R": 8, "gonad L": 8, "ink gland": 9, "ink mucus gland": 8, "adrenal gland R": 7, "adrenal gland L": 7, "thyroid gland": 8, "thymus": 8, "buccal mass": 9, "salivary gland R": 7, "salivary gland L": 7,
             "mesenteric fat body": 8, "pelvic fat pad": 7, "heart fat pad": 6, "crown cushion": 7, "brain base cushion": 7, **{f"pelvic floor muscle {j+1}": 7 for j in range(7)}}
    hollow = {"stomach": 9, "crop": 8, "bladder": 8, "gall bladder": 6, "ink sac": 8, "voice chest": 7, "resonator L": 6, "resonator R": 6, **{f"intake sac {j+1}": 7 for j in range(7)}, **{f"exhaust sac {j+1}": 7 for j in range(7)}, **{f"hydraulic bladder {j+1}": 7 for j in range(7)}, **{f"limb heart {j+1}": 6 for j in range(7)}, **{f"ink reservoir {j+1}": 6 for j in range(7)}}
    for n, lev in {**solid, **hollow}.items():
        sh = n in hollow; w = B.m["rep"].get(n, {}).get("wall_m", .006); c = B.cloud(n, 5*2**lev, *((-max(.92*w, .008), -.06*w) if sh else ())); t = T.title(n); vent = {"liver R": 1, "liver L": 1}.get(n, 0)
        if len(c) < 30: continue
        for kind, sysn, mat, tr, f, d in (("artery", "arterial", "arterial wall", "Artery", .85, 0), ("vein", "venous", "venous wall", "Vein", .9, 0), ("nerve", "nervous", "nerve", "Visceral nerve", 1., -1)):
            e = B.ends.get((tr, n)) or (B.ends.get(("Portal vein", n)) if kind == "vein" else None); q = c[(0 if kind == "artery" else 1 if kind == "vein" else 2)::3]
            if e: root, r, stem = e[0], min(e[1]*f, .022), None
            else: root, r, s = B.tap(sysn, q, .0042 if kind != "nerve" else .0028); stem = [root*.5 + s*.5, s]
            B.branch(f"{t} · {kind} branches", sysn, mat, "organ_nerve" if kind == "nerve" else "fine_" + kind, q, root, r if kind != "nerve" else min(r, .0045), lev + d, sh, stem, rmin=1.2e-4)
        if vent:
            e = B.ends.get(("Portal vein", n)) or (B.edges[("Portal vein", "stomach")][0][-1], .028); B.branch(f"{t} · portal branches", "venous", "portal wall", "fine_portal", c[::2], e[0], min(e[1]*.8, .022), lev, rmin=1.5e-4)
            B.branch(f"{t} · bile branches", "digestive", "bile", "bile_tree", c[1::2], B.ends[("Hepatic duct", n)][0], .0070, lev-1, rmin=1.5e-4)
    # glands: duct tree with round secreting ends
    def gland(n, sysn, root, r, lev, mat, amat, info, ainfo, bud):
        c = B.cloud(n, 5*2**lev); t = B.branch(f"{T.title(n)} · ducts", sysn, mat, info, c, root, r, lev, rmin=2e-4); k = F.leaves(t); p = t[0][k]; d = unit(p - t[0][t[2][k]]); m = len(k); x = np.stack((p, p + d*bud*.7, p + d*bud*1.5), 1).reshape(-1, 3)
        B.F.add(f"{T.title(n)} · {ainfo[1]}", sysn, amat, ainfo[0], (x, np.tile([bud*.45, bud, bud*.75], m), np.where(np.arange(3*m) % 3 == 0, -1, np.arange(3*m)-1)))
    gland("ink gland", "ink", B.ends[("Ink supply", "ink gland")][0], .0080, 9, "ink wall", "ink", "ink_gland_ducts", ("ink_lobules", "pigment lobules"), .0042)
    gland("ink mucus gland", "ink", B.ends[("Mucus duct", "ink mucus gland")][0], .0066, 8, "ink wall", "gland", "ink_gland_ducts", ("mucus_lobules", "mucus lobules"), .0040)
    gland("pancreas", "digestive", B.ends[("Bile duct", "pancreas")][0], .0065, 8, "digestive wall", "gland", "gland_ducts", ("acini", "enzyme lobules"), .0040)
    for s in "LR":
        c = B.cloud(f"salivary gland {s}", 300); gland(f"salivary gland {s}", "digestive", c[np.linalg.norm(c[:, :2], axis=1).argmin()], .0040, 7, "digestive wall", "gland", "gland_ducts", ("acini", "saliva lobules"), .0032)
        gland(f"kidney {s}", "excretory", B.ends[("Ureter", f"kidney {s}")][0], .0085, 10, "excretory pale", "arterial wall", "collecting_ducts", ("glomeruli", "filter knots"), .0020)
    B.log("organ trees done")


def hearts(B):
    """Coronary vessels over the ventricles, the heart's own wiring, feeding vessels of the atria."""
    ao = B.R["aorta"][0]
    for n, lev, r in (("left ventricle", 9, .0085), ("right ventricle", 8, .0070), ("left atrium", 7, .0045), ("right atrium", 7, .0045)):
        w = B.m["rep"][n]["wall_m"]; out = B.cloud(n, 2600, -max(.25*w, .008), -.0005); deep = B.cloud(n, 1600, -max(.95*w, .009), -.3*w); root = ao[2]; s = out[F.nearest(root[None], out)[0]]; t = T.title(n)
        B.branch(f"{t} · coronary arteries", "heart", "arterial wall", "coronary", out[::2], root, r, lev, True, [root*.4 + s*.6, s], rmin=1.5e-4)
        ra = B.own["right atrium"].mean(0); s2 = out[F.nearest(ra[None], out)[0]]; B.branch(f"{t} · coronary veins", "heart", "venous wall", "coronary", out[1::2], ra, r*1.1, lev, True, [ra*.3 + s2*.7, s2], rmin=1.5e-4)
        B.branch(f"{t} · deep feeders", "heart", "arterial wall", "coronary", deep, s, r*.6, lev-1, True, rmin=1.5e-4)
        inn = B.cloud(n, 1200, -w - .005, -.8*w); node = B.own["right atrium"][B.own["right atrium"][:, 2].argmax()]; s3 = inn[F.nearest(node[None], inn)[0]] if len(inn) > 40 else None
        if s3 is not None: B.branch(f"{t} · beat wiring", "heart", "nerve", "conduction", inn, node, .0030, lev-1, True, [node*.5 + s3*.5, s3], rmin=2e-4)
    node = B.own["right atrium"][B.own["right atrium"][:, 2].argmax()]; B.P.add("Beat node", "heart", "nerve", ellipsoid(node, (.012, .010, .012), 6, 9), "conduction")


def lungs(B):
    out = []
    for j in range(7):
        n = f"lung {j+1}"; c = B.cloud(n, 15000, hi=-.004); z = c[:, 2]; near = lambda q, a: q[np.linalg.norm(q - a, axis=1).argmin()]; lo, hi = c[z.argmin()], c[z.argmax()]; si = near(B.own[f"intake sac {j+1}"], lo); se = near(B.own[f"exhaust sac {j+1}"], hi)
        a, v = B.ends[("Pulmonary artery", n)], B.ends[("Pulmonary vein", n)]; root, r, s = B.tap("nervous", c, .003); A, X, m = U.build(B.F, j, c, (lo, .031), (hi, .031), (a[0], min(a[1]*.72, .022)), (v[0], min(v[1]*.72, .022)), s)
        B.F.add(f"Lung {j+1} nerve", "nervous", "nerve", "organ_nerve", F.polyline(resample(np.array([root, root*.5+s*.5, s]), 5), .0026)); out.append((A, X, m))
        for k, (nm, a0, s0, mat) in enumerate((("intake", lo, si, "airway wall"), ("exhaust", hi, se, "airway out"))):      # main bronchus with its rings and its one-way flap
            u = unit(a0 - s0); p = np.array([s0 - u*.035, (s0+a0)/2, a0 + u*.012]); W.layered(B.P, f"Lung {j+1} main {nm} bronchus", "respiratory", "airway", resample(p, 7), .0365, .0055, None, "bronchus"); f = u if k == 0 else -u
            B.V.passive(f"Lung {j+1} {nm} flap", "respiratory", (s0+a0)/2, f, .029, 1.2*kPa, n=3, bulge=False, where="lung"); B.V.active(f"Lung {j+1} {nm} bronchus muscle", "respiratory", s0 + u*.006, u, .038, 1.5*kPa, rings=2, folds=False, where="lung")
    B.airtrees = out; B.log("lungs done")


def tuck(t, depth=.006):
    """Pull nodes that came too close to the outer skin back under it."""
    p = t["p"].astype(np.float32)
    for _ in range(4):
        f = T.outer_skin(p); k = f > -depth
        if not k.any(): break
        q = p[k]; g = np.stack([T.outer_skin(q + .004*np.eye(3, dtype=np.float32)[a]) - T.outer_skin(q - .004*np.eye(3, dtype=np.float32)[a]) for a in range(3)], 1); p[k] = q - unit(g)*(f[k] + depth + .001)[:, None]
    t["p"] = p


def wall(B):
    """Body wall: 7 columns x 18 levels x 2 sides, each patch with its own artery, vein and nerve."""
    Z = (O.Z_COL[2:] + O.Z_COL[1:-1])/2; Z = Z[Z > 3.98]; h = O.Z_COL[1]-O.Z_COL[0]; rng = np.random.default_rng(12); n = 0
    for j in range(7):
        for k, z0 in enumerate(Z):
            Rl = float(np.linalg.norm(P.on_wall(O.wall_angle(P.ANG[j], z0), z0, .10)[:2])); s0 = float(P.wall_scale(z0)); zt = z0 + h/2 if k + 1 < len(Z) else 9.60
            def warp(q):
                a = P.ANG[j] + q[:, 0]/Rl; z = np.clip(q[:, 2], P.Z0+.02, P.Z1-.02); return P.on_wall(O.wall_angle(a, z), z, q[:, 1]*P.wall_scale(z)/s0)
            for s in (-1, 1):
                m = 420; a = s*rng.uniform(.045, Rl*np.pi/7, m*3); z = rng.uniform(z0 - h/2, zt, m*3); full = P.WALL*s0; d = rng.uniform(.004, full*.93, m*3); skin = rng.random(m*3) < .5; d[2*m:] = np.where(skin[2*m:], rng.uniform(.002, .016, m), d[2*m:]); q = np.stack((a, d, z), 1); sd = "left" if s < 0 else "right"
                for i, (nm, sysn, mat, t0, dep, r, lev) in enumerate((("artery", "arterial", "arterial wall", -.0205, .154, .0046, 7), ("vein", "venous", "venous wall", .0205, .154, .0052, 7), ("nerve", "nervous", "nerve", 0., .094, .0036, 7))):
                    y = full + dep; o = (i-1)*.012; root = np.array([t0, y, z0 + o]); stem = [np.array([s*.046, full + .085, z0 + o]), np.array([s*.071, full + .030, z0 + o]), np.array([s*.085, full*.86, z0 + o])]
                    B.F.add(f"Wall {nm} {j+1}.{k+1} {sd}", sysn, mat, "wall_" + nm, F.grow(q[i*m:(i+1)*m], root, r, lev, seed=n, stem=stem, warp=warp, fine=.09, rmin=1.5e-4)); n += 1
    # skin over the hips and leg roots
    sk = next(p for p in B.P if p["name"] == "Skin of the trunk")["v"].astype(float); sk = sk[(sk[:, 2] < 4.02)]; an = np.arctan2(sk[:, 1], sk[:, 0])
    for j in range(7):
        d = (an - P.ANG[j] + np.pi) % TAU - np.pi; c = sk[np.abs(d) < np.pi/7]; c = c - .031*unit(c - np.array([0, 0, 3.1]))
        for kind, mat, r in (("arterial", "arterial wall", .0048), ("venous", "venous wall", .0054), ("nervous", "nerve", .0036)):
            root, r, s = B.tap(kind, c, r); B.branch(f"Hip skin {'artery' if kind == 'arterial' else 'vein' if kind == 'venous' else 'nerve'} {j+1}", kind, mat, "wall_" + ("artery" if kind == "arterial" else "vein" if kind == "venous" else "nerve"), c, root, r, 8, True, [root*.5+s*.5, s], rmin=1.5e-4); tuck(B.F.items[-1])
    B.log("body wall done")


def muscle_title(n):
    """hip levator0.3 -> Hip levator 1, part 4."""
    g = re.match(r"([a-z ]+?)(\d+)(?:\.(-?\d+))?$", n)
    if not g: return n[0].upper() + n[1:]
    t = f"{g[1][0].upper()+g[1][1:].rstrip()} {int(g[2])+1}"; k = g[3]; return t if k is None else t + (", left" if k == "-1" else ", right" if "depressor" in n else f", part {int(k)+1}")


def muscles(B):
    """Supply of the deep muscles. Long muscles get many entries, as real ones do."""
    rng = np.random.default_rng(21)
    for name, v in B.R.items():
        if not isinstance(v, tuple) or v[2] != "muscle": continue
        q, r, _ = v; L_ = length(q); parts = max(1, round(L_/.46)); n = 300; u = rng.random(parts*n); r = np.broadcast_to(r, (len(q),)); x = np.linspace(0, 1, len(q)); c = np.stack([np.interp(u, x, q[:, a]) for a in range(3)], 1); rr = np.interp(u, x, r); g = rng.normal(size=(len(u), 3)); c = c + unit(g)*(rr*.90*rng.random(len(u))**(1/3))[:, None]
        for k in range(parts):
            w = c[(u >= k/parts) & (u < (k+1)/parts)]
            for i, (kind, mat, r0, nm) in enumerate((("arterial", "arterial wall", .0040, "artery"), ("venous", "venous wall", .0046, "vein"), ("nervous", "nerve", .0034, "nerve"))):
                y = w[i::3]; root, r1, s = B.tap(kind, y, r0); B.branch(f"{muscle_title(name)} · {nm} {k+1}", kind, mat, "muscle_" + nm, y, root, r1, 6, False, [root*.5+s*.5, s], rmin=1.5e-4)
    # every vertebra: a feeding artery and a vein into the marrow
    for j in range(7):
        a, v = B.R[f"radial artery{j}"][0], B.R[f"radial vein{j}"][0]
        for k, z in enumerate(O.Z_COL[:-1]):
            c = O.column_axis(j, z); w = c + rng.normal(0, 1, (40, 3))*[.014, .014, .035]
            for nm, sysn, mat, q in (("artery", "arterial", "arterial wall", a), ("vein", "venous", "venous wall", v)):
                root = q[np.abs(q[:, 2]-z+.05).argmin()]; m = unit(np.cross([0, 0, 1.], c*[1, 1, 0])); o = root + (c-root)*.45 + m*(.044 if nm == "vein" else -.044); B.F.add(f"Bone {nm} {j+1}.{k+1}", sysn, mat, "bone_vessel", F.grow(w, root, .0016, 5, seed=k, stem=[o, c + (o-c)*.3], fine=.09))
    B.log("muscle and bone supply done")


def gut(B):
    """Mesentery: a shortest-path tree that runs between the loops, then rings around the gut wall."""
    path = resample(B.m["gut"], int(length(B.m["gut"])/.02)); ro = B.b["r_int_out"]; lo, hi = path.min(0) - .07, path.max(0) + .07; h = .017; n = np.ceil((hi-lo)/h).astype(int) + 1; M = TubeMap([(path, ro)], lo, hi + h, h=h, cap=.05); D = M.d[:n[0], :n[1], :n[2]]
    cost = 1 + 14*np.clip(.006 - D, 0, .045)/.045; root = B.ends[("Artery", "intestine")][0]; s = tuple(np.clip(np.round((root-lo)/h).astype(int), 0, n-1)); dist = np.full(n, 1e9); dist[s] = 0; prev = {}; heap = [(0., s)]; NB = [(a, b, c, (a*a+b*b+c*c)**.5) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) if (a, b, c) != (0, 0, 0)]
    while heap:
        d, c = heapq.heappop(heap)
        if d > dist[c]: continue
        for a, b_, e, l in NB:
            q = (c[0]+a, c[1]+b_, c[2]+e)
            if min(q) < 0 or q[0] >= n[0] or q[1] >= n[1] or q[2] >= n[2]: continue
            v = d + l*.5*(cost[c] + cost[q])
            if v < dist[q] - 1e-9: dist[q] = v; prev[q] = c; heapq.heappush(heap, (v, q))
    t, e1, e2 = frames(path); step = 6; idx = np.arange(3, len(path)-3, step); ring = []; cells = {s: 0}; pts = [root]; par = [-1]; load = [0.]; tips = []
    for i in idx:
        a = np.arange(8)*TAU/8; q = path[i] + (ro + .004)*(np.cos(a)[:, None]*e1[i] + np.sin(a)[:, None]*e2[i]); c = np.clip(np.round((q-lo)/h).astype(int), 0, n-1); k = dist[tuple(c.T)].argmin(); x = tuple(c[k]); chain = [x]
        while chain[-1] not in cells: chain.append(prev[chain[-1]])
        at = cells[chain[-1]]
        for y in chain[-2::-1]: pts.append(lo + h*np.array(y)); par.append(at); load.append(0.); at = cells[y] = len(pts)-1
        pts.append(q[k]); par.append(at); load.append(1.); tips.append((i, len(pts)-1, a[k]))
    load = np.array(load); par = np.array(par)
    for i in range(len(par)-1, 0, -1): load[par[i]] += load[i]
    p = np.array(pts); rr = .0145*(np.maximum(load, .3)/load[0])**(1/3); base = F.smooth_nodes((p, rr, par), 3); off = np.array([.0045, 0, .0030])
    B.F.add("Mesenteric arteries", "arterial", "arterial wall", "mesentery", base); r2 = B.ends[("Portal vein", "intestine")][0]; v = base[0] + off; v[0] = r2; B.F.add("Mesenteric veins", "venous", "portal wall", "mesentery", (v, rr*1.15, par)); v = base[0] - off; B.F.add("Mesenteric nerves", "nervous", "nerve", "mesentery", (v, np.minimum(rr*.35, .0026), par))
    for nm, sysn, mat, o, r0 in (("arteries", "arterial", "arterial wall", 0., .0013), ("veins", "venous", "portal wall", .004, .0015)):
        X = []
        for i, _, a0 in tips:                              # straight vessels embrace the gut from both sides and fork twice
            c = path[i] + o*t[i]; P_, R_, Q_ = [c + (ro+.002)*(np.cos(a0)*e1[i] + np.sin(a0)*e2[i])], [r0], [-1]
            for s_ in (-1, 1):
                at = 0
                for k in range(1, 6):
                    w = a0 + s_*k*.52; P_.append(c + (ro+.0012)*(np.cos(w)*e1[i] + np.sin(w)*e2[i]) + t[i]*.004*k*s_); R_.append(r0*.79*.93**k); Q_.append(at); at = len(P_)-1
                    if k in (2, 4):
                        for g in (-1, 1): w2 = w + .18*s_; P_.append(c + (ro+.0010)*(np.cos(w2)*e1[i] + np.sin(w2)*e2[i]) + t[i]*g*.030); R_.append(r0*.42); Q_.append(at)
            X.append((np.array(P_), np.array(R_), np.array(Q_)))
        B.F.add(f"Gut wall {nm}", sysn, mat, "gut_rings", F.join(X))
    B.F.add("Gut nerve net", "nervous", "nerve", "gut_nerves", W.gut_nerves(path, ro-.002)); fo, vi = W.gut_lining(path, B.b["r_int"]); B.F.add("Gut ring folds", "digestive", "mucosa", "gut_folds", fo); B.F.add("Gut villi", "digestive", "gut pale", "villi", vi)
    q = resample(path, int(length(path)/.042)); m = len(q); cut = [0, int(.12*m), int(.62*m), m]
    for nm, a, z, mat in (("Duodenum", 0, 1, "digestive wall"), ("Jejunal loops", 1, 2, "mucosa"), ("Ileal loops", 2, 3, "gut pale")):
        w = q[max(cut[a]-1, 0):cut[z]]; from heptapod.genesis56.valves import shell
        B.P.add(nm, "digestive", mat, shell(w, np.full(len(w), ro), .0042, 9), "intestine"); B.P.add(nm + " lining", "digestive", "mucosa", shell(w, np.full(len(w), ro-.0045), .0024, 8), "gut_folds"); B.P.add(nm + " contents", "digestive", "digestive contents", sweep(w, B.b["r_int"]*.80, 7), "intestine", nested=False)
    B.log("gut done")
