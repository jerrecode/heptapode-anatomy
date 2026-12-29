"""Fine supply, layered tubes and valves of one leg and foot (shown seven times)."""
import numpy as np
from heptapod.anatomy import foot43
from heptapod.anatomy.digit44 import Digit
from heptapod.anatomy.fibers46 import tracks
from heptapod.physiology.vascular45 import routes
from heptapod.genesis55 import plan as P, limb as L
from heptapod.genesis55.core import TAU, resample, smooth, unit, length, sweep, ellipsoid
from heptapod.genesis56 import trees as F, tubes as W

G = "limb"; T0 = .040


def build(B):
    rng = np.random.default_rng(41); R0 = P.LIMB_R0; Lx = length(P.limb_center(np.linspace(0, 1, 200))); rad = .19; line = L.line; TT = np.linspace(T0, .985, 64); s = L.scale(TT)
    add = lambda n, sy, mt, i, t: B.F.add(n, sy, mt, i, t, G)
    # main tubes with real walls
    C = L.CONDUITS
    for nm, key, sy, kind, wall, fluid, info in (("Limb artery", "artery", "arterial", "artery", .0095, "oxygenated blood", "limb_artery"), ("Deep limb vein 1", "deep vein 1", "venous", "vein", .0030, "deoxygenated blood", "limb_vein"), ("Deep limb vein 2", "deep vein 2", "venous", "vein", .0030, "deoxygenated blood", "limb_vein"),
                                                  ("Hydraulic line", "hydraulic line", "hydraulic", "fluid", .0034, "hydraulic fluid", "hydraulic_line"), ("Ink duct", "ink duct", "ink", "ink", .0040, "ink", "ink_duct"), ("Lymph duct", "lymph duct", "immune", "lymph", .0014, "lymph fluid", "lymph")):
        p = line(key, TT); r = C[key][2]*s; W.layered(B.P, nm, sy, kind, resample(p, 40), np.interp(np.linspace(0, 1, 40), np.linspace(0, 1, 64), r), wall, fluid, info, G, 11, taper_wall=True)
        if kind in ("artery", "ink", "fluid"): add(f"{nm} muscle spirals" if kind != "fluid" else f"{nm} spring coils", sy, {"artery": "muscle", "ink": "muscle", "fluid": "elastin"}[kind], "spiral", W.spirals(p, r, .030, 2, .0008))
        if kind in ("artery", "vein"): add(f"{nm} wall feeders", "arterial", "arterial wall", "wall_feeders", W.wall_feeders(p, r, .06, .0007))
    # links from the hip routes of V55 to the leg tubes that begin beside the femur neck
    pt = lambda t, a, r: P.limb_point(np.array([t]), np.deg2rad(a), r)[0]; h = P.limb_center(0.); d, n, b = (x[0] for x in P.limb_frame(np.array([0.]))); side = lambda a, r, ax: h + ax*d + r*(np.cos(np.deg2rad(a))*n + np.sin(np.deg2rad(a))*b)
    for nm, sy, mat, r, q in (("Ink leg link end", "ink", "ink wall", .0085, [side(-36, .212, -.09), side(-48, .207, 0), side(-66, .180, .07), line("ink duct", TT[:1])[0]]), ("Lymph leg link end", "immune", "lymph", .0062, [side(-70, .216, -.09), side(-74, .207, 0), side(-100, .186, .07), line("lymph duct", TT[:1])[0]]), ("Deep vein cross link", "venous", "venous wall", .0125, [line("deep vein 2", TT[2:3])[0], pt(.046, 90, .1880), line("deep vein 1", TT[1:2])[0]])):
        add(nm, sy, mat, "leg_link", F.polyline(resample(smooth(np.array(q), 3), 12), r))
    for nm, key, sy in (("Artery", "artery", "arterial"), ("Vein", "deep vein 1", "venous"), ("Hydraulic", "hydraulic line", "hydraulic")):
        a = line(key, np.array([.035]))[0]; e = line(key, TT[:2]); B.P.add(f"{nm} leg link", sy, {"arterial": "arterial wall", "venous": "venous wall", "hydraulic": "hydraulic wall"}[sy], sweep(np.array([a - (e[0]-a)*.2, e[0]]), C[key][2]*.97, 11), "leg_link", group=G)
    # section supply in unrolled coordinates (around, outward, along), so nothing cuts through the bone
    def warp(q): return P.limb_point(np.clip(q[:, 2]/Lx, 0, 1), q[:, 0]/rad, q[:, 1])
    Tm = np.linspace(.055, .975, 25)
    for k in range(len(Tm)-1):
        t0, t1 = Tm[k], Tm[k+1]; tm = (t0+t1)/2; sc = float(L.scale(tm))
        for nm, sy, mat, a0, r0, r, lev in (("artery", "arterial", "arterial wall", 90, .1525, .0046, 6), ("vein", "venous", "venous wall", 107.5, .1515, .0052, 6), ("nerve", "nervous", "nerve", -90, .1500, .0044, 7)):
            for sg in (-1, 1):
                m = 5*2**lev; g = np.deg2rad(a0) + sg*rng.uniform(.10, np.pi*.985, m); w = rng.uniform(.130, .262, m); w[: m//4] = rng.uniform(.252, .268, m//4); z = rng.uniform(t0, t1, m)*Lx; q = np.stack((g*rad, w, z), 1); o = np.array([np.deg2rad(a0)*rad, r0, tm*Lx]); st = [o + [sg*.022, .034, 0], o + [sg*.060, .040, 0]]
                add(f"Leg {nm} {k+1} {'dorsal' if sg < 0 else 'ventral'}", sy, mat, "leg_" + nm, F.grow(q, o, r*sc, lev, seed=k*7+sg+1, stem=st, warp=warp, rmin=1.5e-4, fine=.05))
        if k >= 3:                                         # marrow vessels of each leg bone
            c = P.limb_center(np.array([tm]))[0]; o = line("artery", np.array([tm]))[0]; add(f"Leg bone artery {k-2}", "arterial", "arterial wall", "bone_vessel", F.grow(c + rng.normal(0, 1, (40, 3))*.022*sc, o, .0016*sc, 5, seed=k, stem=[o*.45+c*.55], fine=.05))
    add("Femur spongy bone", "skeleton", "bone", "spongy", bones_spongy()); femur_vessels(add, line, rng)
    foot(B, add, rng); valves(B, C, line, TT, s); B.log("leg done")


def bones_spongy():
    from heptapod.genesis56.bones import trabeculae
    return trabeculae()


def femur_vessels(add, line, rng):
    h = P.limb_center(0.); q = h + .100*unit(rng.normal(size=(500, 3)))*rng.random((500, 1))**(1/3); q = np.vstack((q, P.limb_center(rng.uniform(.03, .20, 400)) + rng.normal(0, .026, (400, 3))))
    for nm, sy, mat, key in (("artery", "arterial", "arterial wall", "artery"), ("vein", "venous", "venous wall", "deep vein 1")):
        o = line(key, np.array([.115]))[0]; c = P.limb_center(np.array([.115]))[0]; add(f"Femur feeding {nm}", sy, mat, "bone_vessel", F.grow(q[0 if nm == "artery" else 1::2], o, .0036, 8, stem=[o*.4+c*.6], rmin=1.5e-4))


def foot(B, add, rng):
    O_ = np.array([P.FOOT_R, 0, 0.]); ctl = [foot43.Control()]*7; tr, rec = tracks(); inside = np.vstack([x["p"] for x in tr]); rec = np.array([r["point"] for r in rec]); rt = routes(0, ctl)
    for d in range(7):
        D = Digit(d, ctl[d]); W_ = lambda q: D.forward(np.column_stack((np.clip(q[:, 0], 0, foot43.L*.995), q[:, 1:]))) + O_
        s0 = inside[:, 0].min(); base = inside[inside[:, 0] < s0 + .06].mean(0)
        for nm, sy, mat, r, lev, off, k in (("arteries", "arterial", "arterial wall", .0050, 8, (0, .006, 0), 0), ("veins", "venous", "venous wall", .0056, 8, (0, -.006, 0), 1), ("nerves", "nervous", "nerve", .0042, 9, (0, 0, .006), None)):
            c = inside[rng.integers(0, len(inside), 6*2**lev)] + rng.normal(0, .0015, (6*2**lev, 3))
            if k is None: c[::3] = rec[rng.integers(0, len(rec), len(c[::3]))]
            t = F.grow(c, base + off, r, lev, seed=d, rmin=1e-4, warp=W_, fine=.07); add(f"Toe {d+1} {nm}", sy, mat, "toe_" + nm, t)
            if k is not None: q = rt[k]["branches"][d][-1] + O_; add(f"Toe {d+1} {nm} stem", sy, mat, "toe_" + nm, F.polyline(resample(np.array([q, (q + t[0][0])/2 + [0, 0, .006], t[0][0]]), 5), r))
            else: q = O_ + (rt[0]["ring"][d][0]*[1.02, 1.02, 1] if d < len(rt[0]["ring"]) else [0, 0, .12]); add(f"Toe {d+1} nerve stem", sy, mat, "toe_nerves", F.polyline(resample(np.array([q + [0, 0, .014], (q + t[0][0])/2 + [0, 0, .010], t[0][0]]), 6), r))
    ring = np.vstack([q[:-1:4] for q in rt[0]["ring"]]); ring = np.vstack((ring, ring[:1]))*[1.02, 1.02, 1] + O_ + [0, 0, .014]; add("Foot nerve ring", "nervous", "nerve", "toe_nerves", F.polyline(ring, .0042)); e = L.line("nerve cord", np.array([.96, .985])); i = np.linalg.norm(ring - e[-1], axis=1).argmin(); add("Foot nerve stem", "nervous", "nerve", "toe_nerves", F.polyline(resample(smooth(np.array([e[0], e[1], (e[1]+ring[i])/2 + unit(e[1]-O_-[0, 0, .2])*.03, ring[i]]), 2), 9), .0085))
    # hydraulic manifold: one stiffening line into each toe
    e = L.line("hydraulic line", np.array([.985]))[0]; a = np.arange(22)*TAU/21; m = np.stack((.092*np.cos(a), .092*np.sin(a), np.full(22, .150)), 1) + O_; i = np.linalg.norm(m - e, axis=1).argmin(); add("Foot pressure ring", "hydraulic", "hydraulic wall", "toe_hydraulic", F.polyline(m, .0075)); add("Foot pressure feed", "hydraulic", "hydraulic wall", "toe_hydraulic", F.polyline(resample(np.array([e, (e+m[i])/2, m[i]]), 6), .0075))
    for d in range(7):
        D = Digit(d, ctl[d]); q = np.column_stack((np.linspace(.02, foot43.L*.90, 16), np.zeros(16), np.full(16, inside[:, 2].mean() if False else np.median(inside[:, 2])))); p = D.forward(q) + O_; k = np.linalg.norm(m - p[0], axis=1).argmin(); add(f"Toe {d+1} pressure line", "hydraulic", "hydraulic wall", "toe_hydraulic", F.polyline(np.vstack((m[k], (m[k]+p[0])/2, p)), np.r_[.0050, .0050, np.linspace(.0050, .0018, 16)]))
    # foot ink works: three feeding lobes and a ring of ejector threads
    c = O_ + [0, 0, .105]; t = np.linspace(-1.1, 1.1, 9); th = [F.polyline(c + np.stack((.060*np.cos(f)*np.cos(w), .060*np.cos(f)*np.sin(w), .034*np.sin(f)), 1), .0016) for w in np.arange(16)*TAU/16 for f in [t]]; add("Foot ink ejector muscle", "ink", "muscle", "ink_ejector", F.join(th)); hoop = [F.polyline(c + np.stack((.0605*np.cos(f)*np.cos(a), .0605*np.cos(f)*np.sin(a), np.full(22, .0345*np.sin(f))), 1), .0013) for f in np.linspace(-1, 1, 7)]; add("Foot ink ejector hoops", "ink", "muscle dark", "ink_ejector", F.join(hoop))


def valves(B, C, line, TT, s):
    V = B.V; at = lambda key, t: (line(key, np.array([t]))[0], unit(line(key, np.array([t+.004]))[0] - line(key, np.array([t-.004]))[0]), float(L.scale(t)))
    for t in np.arange(.10, .97, .058):                    # veins: a pocket valve every 19 cm, flow runs up the leg
        for i in (1, 2): c, u, k = at(f"deep vein {i}", t); V.passive(f"Deep vein {i} valve {t:.2f}", "venous", c, -u, .0122*k, 22e3, group=G, bulge=False, where="leg vein")
    for t in np.arange(.14, .97, .09): c, u, k = at("lymph duct", t); V.passive(f"Lymph valve {t:.2f}", "immune", c, -u, .0066*k, 4e3, group=G, bulge=False, where="leg lymph")
    c, u, k = at("artery", .10); V.active("Leg artery gate", "arterial", c, u, .0160*k, 45e3, group=G, where="leg artery"); c, u, k = at("artery", .93); V.active("Foot artery gate", "arterial", c, u, .0160*k, 108e3, group=G, where="leg artery")
    c, u, k = at("hydraulic line", .30); V.passive("Hydraulic hold valve", "hydraulic", c, u, .0100*k, 150e3, n=3, group=G, bulge=False, where="leg pressure line"); c, u, k = at("hydraulic line", .92); V.active("Foot pressure gate", "hydraulic", c, u, .0106*k, 150e3, group=G, smooth=False, where="leg pressure line")
    c, u, k = at("ink duct", .22); V.passive("Ink duct check valve 1", "ink", c, u, .0058*k, 30e3, group=G, bulge=False, where="leg ink duct"); c, u, k = at("ink duct", .70); V.passive("Ink duct check valve 2", "ink", c, u, .0058*k, 30e3, group=G, bulge=False, where="leg ink duct"); c, u, k = at("ink duct", .955); V.active("Ink dosing gate", "ink", c, u, .0060*k, 35e3, group=G, smooth=False, where="leg ink duct")
    O_ = np.array([P.FOOT_R, 0, 0.]); V.active("Ink nozzle iris", "ink", O_ + [0, 0, .040], [0, 0, -1.], .0135, 35e3, group=G, smooth=False, rings=4, dilators=8, where="foot nozzle"); V.passive("Ink nozzle lip valve", "ink", O_ + [0, 0, .070], [0, 0, -1.], .0095, 10e3, n=3, group=G, bulge=False, where="foot nozzle")
