"""Assemble the V55 animal, audit it, and export GLB, viewer data and report."""
import itertools
import json
import time
import numpy as np
from heptapod.genesis55 import plan as P, organs as O, trunk as T, limb as L, checks as C
from heptapod.genesis55.core import (TAU, sweep, resample, smooth, unit, rotz, volume, area, length, grid,
                                      line_field, ellipsoid, TubeMap)
from heptapod.genesis55.route import Router, Tree, bisect_tree, tidy, relax

DESIGN_MASS = 21000.
RHO = {"skin": 1100, "fat": 920, "tendon": 1120, "fascia": 1100, "muscle": 1060, "muscle light": 1060, "muscle dark": 1060, "cardiac muscle": 1055,
       "bone": 1800, "marrow": 980, "cartilage": 1100, "elastin": 1100, "membrane": 1080, "gas": 1.1, "tooth": 2100, "exchange tissue": 420, "lens": 1090,
       "oxygenated blood": 1060, "deoxygenated blood": 1060, "digestive contents": 1040, "urine": 1020, "bile": 1020, "ink": 1100, "hydraulic fluid": 1025, "brain": 1040}


def blood_label(system, r):
    return "deoxygenated blood" if system in ("venous", "pulmonary artery") else "oxygenated blood"


def assemble(log=print, variant=None):
    """Build the V55 body. A later stage can pass a variant that changes sizes, seeds and routes."""
    v = variant; t0 = time.time(); b = v.sizes(DESIGN_MASS) if v else P.sizes(DESIGN_MASS); R = v.fixed(b) if v else O.fixed(b); S = v.specs(b) if v else O.specs(b)
    for o in S:                                      # cavity volumes that must be met exactly
        if o["name"] in ("left ventricle", "right ventricle"): o["lumen_volume"] = b["edv_m3"]
        if o["name"].endswith("atrium"): o["lumen_volume"] = b["atrium_m3"]
    K = O.Packing(S, R); K.solve(); log(f"packed {len(S)} organs in {time.time()-t0:.0f} s"); names = [o["name"] for o in S]
    A = Router(K); log(f"router ready {time.time()-t0:.0f} s"); lum, wa = b["lumen"], b["wall_a"]
    own = {}
    for i, n in enumerate(names):
        g = K.F - K.w[:, None].astype(np.float32); m = (g.argmin(0) == i) & (g[i] < -.004); own[n] = K.p[m]
        del g
    def port(n, tree_pts):                           # surface voxel of an organ nearest to the parent vessel
        q = own[n]; t = np.asarray(tree_pts); d = np.full(len(q), 9.)
        for k in range(0, len(t), max(1, len(t)//200)): d = np.minimum(d, np.linalg.norm(q - t[k], axis=1))
        c = np.clip(np.round((q - A.lo) / A.h).astype(int), 0, A.n - 1); u = np.minimum(A.used[tuple(c.T)], A.free[tuple(c.T)] + .012)    # a fresh hilum, clear of vessels already there
        return q[(d + 6*np.maximum(.045 - u, 0)).argmin()]
    trees = []
    def tree(name, system, roots, r_of, material, flows, start=None):
        t = Tree(name, system, A, roots, r_of, material)
        for n, f in flows:
            i = names.index(n) if n in names else -1; s = port(n, t.pts) if start is None or n not in start else start[n]
            t.add(n, s, f, (i,) if i >= 0 else ())
        trees.append(t); return t
    LV, RV, LA, RA = (own[n] for n in ("left ventricle", "right ventricle", "left atrium", "right atrium"))
    near = lambda q, p: q[np.linalg.norm(q - np.asarray(p), axis=1).argmin()]
    art = np.vstack([R["aorta"][0][6:], R["carotid"][0], R["arterial ring"][0]] + [R[f"limb artery root{j}"][0][-14:] for j in range(7)])
    ven = np.vstack((R["cava.lower"][0], R["cava.upper"][0], R["venous ring"][0]))
    # airways and pulmonary loop first: they are the widest
    lungs = [f"lung {j+1}" for j in range(7)]
    rp = lambda f: 1.12*lum(f)
    tree("Pulmonary artery", "pulmonary artery", [near(RV, (.10, -.30, 7.15))], rp, "venous wall", [(n, 1/7) for n in (lungs[6], lungs[0], lungs[1], lungs[5], lungs[2], lungs[4], lungs[3])])
    tree("Pulmonary vein", "pulmonary vein", [near(LA, (-.30, .02, 7.02))], rp, "arterial wall", [(n, 1/7) for n in (lungs[3], lungs[4], lungs[2], lungs[5], lungs[1], lungs[6], lungs[0])])
    ra = lambda f: float(wa(lum(f)))
    flows = [("liver R", .017), ("liver L", .013), ("stomach", .03), ("crop", .012), ("spleen", .02), ("pancreas", .008), ("kidney R", .035), ("kidney L", .035), ("intestine", .08), ("gonad R", .004), ("gonad L", .004), ("bladder", .004),
             ("ink gland", .004), ("buccal mass", .012), ("voice chest", .004), ("thyroid gland", .002), ("thymus", .002), ("adrenal gland R", .001), ("adrenal gland L", .001), ("mesenteric fat body", .006), ("crown cushion", .004)]
    tree("Artery", "arterial", art, ra, "arterial wall", flows)
    # portal system: gut blood passes the liver before it reaches the heart
    tree("Portal vein", "portal", [port("liver R", own["stomach"][::9])], lambda f: 1.3*lum(f), "venous wall", [("stomach", .03), ("pancreas", .008), ("spleen", .02), ("crop", .012), ("intestine", .08), ("liver L", .06)])
    tree("Vein", "venous", ven, lambda f: 1.22*lum(f), "venous wall", [("liver R", .10), ("liver L", .08), ("kidney R", .035), ("kidney L", .035), ("gonad R", .004), ("gonad L", .004), ("bladder", .004), ("ink gland", .004), ("buccal mass", .012), ("voice chest", .004), ("thyroid gland", .002), ("mesenteric fat body", .006), ("crown cushion", .004)])
    # radial arteries and veins join the pelvic rings
    st = {f"radial {j+1}": R[f"radial artery{j}"][0][0] for j in range(7)}; tree("Radial artery root", "arterial", np.vstack((R["arterial ring"][0], R["aorta"][0][-22:])), lambda f: .0155, "arterial wall", [(n, .03) for n in st], st)
    st = {f"radial {j+1}": R[f"radial vein{j}"][0][0] for j in range(7)}; tree("Radial vein root", "venous", np.vstack((R["venous ring"][0], R["cava.lower"][0][:18])), lambda f: .0175, "venous wall", [(n, .03) for n in st], st)
    # ducts
    duct = lambda r: (lambda f: r)
    tree("Ureter", "excretory", [port("bladder", own["intestine"][::9])], duct(.010), "excretory", [("kidney R", 1), ("kidney L", 1)])
    exit_ = lambda x, z: P.on_wall(O.wall_angle(np.pi/2 - x, z), z, .02)
    tree("Urethra", "excretory", [exit_(-.12, 4.30), exit_(-.12, 4.30) - [0, .14, 0]], duct(.014), "excretory", [("bladder", 1)])
    tree("Gonoduct", "reproductive", [exit_(.12, 4.30), exit_(.12, 4.30) - [0, .14, 0]], duct(.011), "reproductive", [("gonad R", 1), ("gonad L", 1)])
    tree("Bile duct", "digestive", [port("intestine", own["stomach"][::9])], duct(.010), "digestive wall", [("gall bladder", 1), ("pancreas", 1)]); tree("Hepatic duct", "digestive", [port("gall bladder", own["liver R"][::9])], duct(.009), "digestive wall", [("liver R", 1), ("liver L", 1)])
    tree("Ink supply", "ink", [port("ink sac", own["ink gland"][::9])], duct(.009), "ink wall", [("ink gland", 1)])
    hip = lambda j, ang, rad, ax: rotz(P.ANG[j]) @ (P.limb_center(0.) + ax*P.limb_frame(np.array([0.]))[0][0] + rad*(np.cos(np.deg2rad(ang))*P.limb_frame(np.array([0.]))[1][0] + np.sin(np.deg2rad(ang))*P.limb_frame(np.array([0.]))[2][0]))
    if v:
        v.trees(tree, dict(own=own, R=R, hip=hip, port=port, duct=duct, near=near, lum=lum, ven=ven, trees=trees))
    else:
        st = {f"limb {j+1}": hip(j, -36, .212, -.09) for j in range(7)}; tree("Ink main", "ink", [port("ink sac", own["buccal mass"])], duct(.0085), "ink wall", [(n, 1) for n in st], st)
    # voice feed and the visceral nerves
    tree("Voice feed", "vocal", [port("voice chest", own[f"exhaust sac {j+1}"][::9]) for j in range(7)], duct(.017), "airway wall", [(f"exhaust sac {j+1}", 1) for j in range(7)])
    tree("Visceral nerve", "nervous", [O.CAPSULE[0] - [0, -.06, O.CAPSULE[1][2] + .012]], lambda f: .0042*f**.36, "nerve", [("voice chest", 3), ("left atrium", 3), ("right ventricle", 2), ("left ventricle", 4), ("liver R", 2), ("liver L", 2), ("stomach", 4), ("crop", 2), ("pancreas", 1), ("spleen", 1), ("kidney R", 1), ("kidney L", 1), ("intestine", 5), ("bladder", 2), ("gonad R", 1), ("gonad L", 1), ("ink sac", 1), ("adrenal gland R", 1), ("adrenal gland L", 1)])
    tree("Radial nerve root", "nervous", [], duct(.0145), "nerve", []) if False else None
    st = {f"cord {j+1}": R[f"radial nerve{j}"][0][-1] for j in range(7)}; c0 = O.CAPSULE[0]
    tree("Brainstem root", "nervous", [c0 + O.polar(P.ANG[j], .17, -.265)*[1, .85, 1] for j in range(7)], duct(.0145), "nerve", [(n, 1) for n in st], st)
    log(f"routed {sum(len(t.edges) for t in trees)} vessels, ducts and nerves in {time.time()-t0:.0f} s")
    flat = [(t, k, n, p, r) for t in trees for k, (n, p, r) in enumerate(t.tubes())]; pos = {(id(t), k): i for i, (t, k, *_ ) in enumerate(flat)}
    fx = [(k, *v[:2]) for k, v in R.items() if isinstance(v, tuple)] + [("capsule", np.array([O.CAPSULE[0] - [0, 0, .06], O.CAPSULE[0] + [0, 0, .06]]), .245)]
    P1, R1 = relax([dict(tree=t.name, path=p, r=r, parent=pos.get((id(t), t.edges[k]["parent"]), -1)) for t, k, n, p, r in flat], fx, RELATED)
    if hasattr(v, "after_relax"): P1, R1, eased = v.after_relax(flat, P1, R1); log(f"{len(eased)} crossings eased")
    routed = [(t, n, p, r) for (t, k, n, _, _), p, r in zip(flat, P1, R1)]
    for (t, k, *_), p, r in zip(flat, P1, R1): t.edges[k]["final"] = (p, r)
    log(f"vessels relaxed {time.time()-t0:.0f} s")
    extra = TubeMap([(p, r) for _, _, p, r in routed], *O.DOMAIN); K.refit(extra); [K.tune(extra) for _ in range(getattr(v, "TUNES", 3))]
    if hasattr(v, "polish"): v.polish(K, extra); log(f"organ sizes polished {time.time()-t0:.0f} s")
    own = K.voxels(-.004); st = own["stomach"]; i = names.index("intestine"); lo, hi = K.bbox(i)
    coil = getattr(v, "coil", lambda f, lo, hi, b: O.fill_tube(f, lo, hi, b["r_int_out"], b["pitch_int"])); gutpath = smooth(coil(lambda p: K.field(i, p, extra), lo, hi, b), 1); A.block(gutpath, b["r_int_out"])
    link = {}                                        # the two short pieces that join the coil to the stomach and colon
    for k, a, g, r in (("Pylorus", near(st, gutpath[0]), gutpath[0], .036), ("Ileocolic valve", gutpath[-1], R["colon"][0][0], .037)):
        w, _ = A.path(a, g[None], r, (names.index("stomach"),)); link[k] = (tidy(w), r); A.block(w, r)
    extra2 = TubeMap(list(link.values()), *O.DOMAIN); vessel_map = extra; extra = lambda q: np.minimum(vessel_map(q), extra2(q))
    if hasattr(v, "polish"): v.polish(K, extra, tol=.06, rounds=1, skip=("intestine",))          # the two short gut pieces took a bite out of a neighbour
    parts = T.Parts(); rep = {}; T.drape(R)
    T.wall(parts)
    if not v:
        T.skeleton(parts, R)
    T.deep_muscle(parts, R); T.mouth(parts); T.crown(parts, b, rep); T.larynx(parts, R, K, None)
    log(f"wall, skeleton, senses {time.time()-t0:.0f} s"); T.grown(parts, K, extra, rep); log(f"organs meshed {time.time()-t0:.0f} s"); T.gut(parts, gutpath, b, R, rep)
    links(parts, K, R, own, near, gutpath, b, rep, link); vessels(parts, routed, R, b)
    if not v:
        interiors(parts, own, trees, b, rep, K, extra)
    chest_valves(parts, own, near, R, b)
    L.build(parts); log(f"{len(parts)} part meshes {time.time()-t0:.0f} s")
    return dict(b=b, R=R, K=K, S=S, own=own, trees=trees, routed=routed, parts=parts, rep=rep, extra=extra, vessel_map=vessel_map, gut=gutpath, link=link)


RELATED = {"Artery": ("aorta", "carotid", "arterial ring", "limb artery root"), "Vein": ("cava", "venous ring"), "Radial artery root": ("arterial ring", "radial artery", "aorta", "limb artery root"), "Radial vein root": ("venous ring", "radial vein", "cava"),
           "Brainstem root": ("radial nerve", "capsule", "arch", "crown strut"), "Visceral nerve": ("capsule",), "Ink main": ("socket", "limb"), "Voice feed": (), "Lymph trunk": ("cava", "limb"), "Hydraulic balance line": ()}
SYS = {"pulmonary artery": "venous", "pulmonary vein": "arterial", "portal": "venous"}
INFO = {"Pulmonary artery": "pulm_artery", "Pulmonary vein": "pulm_vein", "Artery": "organ_artery", "Portal vein": "portal", "Vein": "organ_vein", "Radial artery root": "radial_vessel", "Radial vein root": "radial_vessel", "Ureter": "ureter", "Urethra": "urethra",
        "Gonoduct": "gonoduct", "Bile duct": "bile", "Hepatic duct": "bile", "Ink supply": "ink_main", "Ink main": "ink_main", "Voice feed": "voice_feed", "Visceral nerve": "visceral_nerve", "Brainstem root": "radial_nerve", "Lymph trunk": "lymph", "Hydraulic balance line": "balance_line", "Mucus duct": "ink_main", "Bubble pipe": "bubble_pipe", "Flute pipe": "flute_pipe", "Ink leg link": "ink_main"}


def pretty(n):
    a, c = n.split(" · "); return f"{a} · {T.title(c)}"


def vessels(parts, routed, R, b):
    for t, n, p, r in routed:
        s = SYS.get(t.system, t.system); mat = {"venous": "venous wall", "arterial": "arterial wall"}.get(s, t.material)
        q = resample(p, max(5, int(length(p)/.035))); parts.add(pretty(n), s, mat, sweep(q, np.interp(np.linspace(0, 1, len(q)), np.linspace(0, 1, len(r)), r), 8), INFO[t.name])
    big = {"aorta": ("Aorta", "aorta"), "carotid": ("Crown artery", "carotid"), "cava.lower": ("Lower great vein", "cava"), "cava.upper": ("Upper great vein", "cava"), "arterial ring": ("Pelvic arterial ring", "pelvic_ring"), "venous ring": ("Pelvic venous ring", "pelvic_ring"), "nerve ring": ("Mouth nerve ring", "nerve_ring")}
    for k, (nm, info) in big.items():
        q, r, s = R[k]; n = max(12, int(length(q)/.04)); u = np.linspace(0, 1, len(q)); q2 = np.stack([np.interp(np.linspace(0, 1, n), u, q[:, a]) for a in range(3)], 1); r2 = np.interp(np.linspace(0, 1, n), u, np.broadcast_to(r, (len(q),)))
        mat = {"arterial": "arterial wall", "venous": "venous wall", "nervous": "nerve"}[s]; parts.add(nm, s, mat, sweep(q2, r2, 14), info)
        if s != "nervous": parts.add(nm + " contents", s, "oxygenated blood" if s == "arterial" else "deoxygenated blood", sweep(q2, r2*(.80 if s == "arterial" else .9), 12), info)
    for j in range(7):
        for k, nm, s, mat, info in (("radial nerve", "Radial nerve cord", "nervous", "nerve", "radial_nerve"), ("radial artery", "Radial artery", "arterial", "arterial wall", "radial_vessel"), ("radial vein", "Radial vein", "venous", "venous wall", "radial_vessel"),
                                     ("limb artery root", "Limb artery root", "arterial", "arterial wall", "limb_artery"), ("limb vein root", "Limb vein root", "venous", "venous wall", "limb_vein"), ("limb nerve root", "Limb nerve root", "nervous", "nerve", "limb_cord"), ("nerve ring link", "Nerve ring link", "nervous", "nerve", "nerve_ring"), ("hydraulic root", "Hydraulic root", "hydraulic", "hydraulic wall", "hydraulic_line")):
            q, r, _ = R[f"{k}{j}"]; q2 = resample(q, max(8, int(length(q)/.045))); parts.add(f"{nm} {j+1}", s, mat, sweep(q2, np.interp(np.linspace(0, 1, len(q2)), np.linspace(0, 1, len(q)), np.broadcast_to(r, (len(q),))), 9), info)
        # ganglia on the cord at every second ossicle and arcades that feed the body wall
        q = R[f"radial nerve{j}"][0]
        for k, z in enumerate(O.Z_COL[1:-1:2]): i = np.abs(q[:, 2] - z).argmin(); parts.add(f"Radial ganglion {j+1}.{k+1}", "nervous", "ganglion", ellipsoid(q[i], (.020, .020, .028), 6, 9), "radial_nerve")
        for k, z in enumerate((O.Z_COL[2:-1] + O.Z_COL[3:])/2 if len(O.Z_COL[2:-1]) == len(O.Z_COL[3:]) else O.Z_COL[3:]):
            for s in (-1, 1):
                a = np.linspace(P.ANG[j] + s*.115, P.ANG[j] + s*(np.pi/7 - .015), 7)
                for off, sysn, mat, r, nm in ((-.016, "arterial", "arterial wall", .0036, "artery"), (0, "venous", "venous wall", .0042, "vein"), (.016, "nervous", "nerve", .0028, "nerve")):
                    zz = np.full(7, z + off); parts.add(f"Wall {nm} {j+1}.{k+1} {'left' if s < 0 else 'right'}", sysn, mat, sweep(P.on_wall(O.wall_angle(a, zz), zz, (P.DEPTH[5] + P.DEPTH[6])/2*P.wall_scale(zz)), np.linspace(r, r*.45, 7), 4), "wall_vessel")


def links(parts, K, R, own, near, gut, b, rep, link):
    """Short deliberate junctions between touching hollow organs."""
    def tube(name, sysn, wm, lm, pts, r, w, info, sides=12):
        T.tube_pair(parts, name, sysn, wm, lm, resample(smooth(np.array(pts), 3), 14), r, w, info, sides)
    st, cr = own["stomach"], own["crop"]; c = near(st, cr.mean(0)); d = near(cr, c)
    tube("Cardia (crop to stomach)", "digestive", "digestive wall", "digestive contents", [d - .05*unit(c-d), (c+d)/2, c + .05*unit(c-d)], .034, .010, "stomach")
    e = R["esophagus"][0][-1]; d = near(cr, e); tube("Esophagus mouth of the crop", "digestive", "digestive wall", "digestive contents", [e, d + .03*unit(d-e+1e-6)], .046, .014, "esophagus")
    for k, info in (("Pylorus", "pylorus"), ("Ileocolic valve", "colon")):
        q, r = link[k]; T.tube_pair(parts, k if k == "Pylorus" else "Terminal ileum and ileocolic valve", "digestive", "digestive wall", "digestive contents", resample(q, max(8, int(length(q)/.03))), r, .010, info, 12)
    rep["gut_links_m"] = {k: length(v[0]) for k, v in link.items()}
    for j in range(7):
        a = O.MID[j]; lu, i, x = own[f"lung {j+1}"], own[f"intake sac {j+1}"], own[f"exhaust sac {j+1}"]
        for nm, z, sac in (("Intake", 6.16, i), ("Exhaust", 7.745, x)):
            th = O.wall_angle(a, z); pts = [P.on_wall(th, z, d) for d in (.001, .10, .20, .27)]
            tube(f"{nm} airway {j+1}", "respiratory", "airway wall", "gas", pts, .0275, .0055, "airway")
            s = pts[0]; u = unit(pts[0] - pts[1]); t = np.cross([0, 0, 1.], u); A = np.linspace(0, TAU, 21); parts.add(f"{nm} pore rim {j+1}", "respiratory", "muscle", sweep(s + .034*(np.cos(A)[:, None]*t + np.sin(A)[:, None]*[0, 0, 1.]), .0085, 7), "airway")
            for sg in (-1, 1):
                g = pts[1]; parts.add(f"{nm} valve flap {j+1} {'left' if sg < 0 else 'right'}", "respiratory", "valve", sweep(np.array([g + sg*t*.019, g + sg*t*.010 + (-u if nm == "Intake" else u)*.022]), .0022, 6, r2=.012, up=t), "airway")
        for nm, sac, lowest in (("Lung inlet", i, True), ("Lung outlet", x, False)):
            c = lu[lu[:, 2].argmin() if lowest else lu[:, 2].argmax()]; s = near(sac, c); d = unit(c - s); tube(f"{nm} {j+1}", "respiratory", "airway wall", "gas", [s - d*.03, (s+c)/2, c + d*.03], .034, .005, "airway")
    for nm, x, z, r, info in (("Anal", 0, 4.08, .050, "colon"), ("Urinary", -.12, 4.30, .018, "urethra"), ("Genital", .12, 4.30, .015, "gonoduct")):
        th = O.wall_angle(np.pi/2 - x, z); A = np.linspace(0, TAU, 25)
        for k, d in enumerate((.004, .10, .15)):
            c = P.on_wall(th, z, d); u = unit(P.on_wall(th, z, 0) - P.on_wall(th, z, .05)); t = np.cross([0, 0, 1.], u); parts.add(f"{nm} sphincter {k+1}", {"colon": "digestive", "urethra": "excretory", "gonoduct": "reproductive"}[info], "muscle", sweep(c + (r + .010)*(np.cos(A)[:, None]*t + np.sin(A)[:, None]*[0, 0, 1.]), .0095, 6), info)
    # voice outlets on either side of the front column
    for s in (-1, 1):
        a = P.ANG[0] + s*.30; z = 8.36; th = O.wall_angle(a, z); tube(f"Voice outlet {'left' if s < 0 else 'right'}", "vocal", "airway wall", "gas", [[0, -.02, 8.26], [s*.03, -.10, 8.34], P.on_wall(th, z, .22), P.on_wall(th, z, .001)], .036, .006, "voice_outlet")
    c = own["voice chest"].mean(0); tube("Voice chest neck", "vocal", "airway wall", "gas", [c + [0, 0, .03], [0, -.02, 7.66]], .050, .007, "trachea")
    for s, n in ((-1, "resonator L"), (1, "resonator R")): q = near(own[n], (0, -.02, 8.12)); tube(f"Resonator neck {'left' if s < 0 else 'right'}", "vocal", "airway wall", "gas", [[s*.03, -.02, 8.14], q + [s*.03, 0, 0]], .022 if s < 0 else .019, .004, "resonator")


def interiors(parts, own, trees, b, rep, K, extra):
    """Vessel trees and air tubes inside solid organs. Representative branches, down to about 3 mm."""
    ends = {}
    for t in trees:
        for e in t.edges: ends[(t.name, e["target"])] = (e["final"][0][0], float(e["final"][1][0]))
    def inner(org, cut):                    # voxel cloud away from the surface
        i = [o["name"] for o in K.O].index(org); q = own[org]; f = K.field(i, q[:, None], extra)[:, 0]; return q[f < -cut]
    n = 0
    for org, lev, items in ([("liver R", 7, (("Artery", "arterial", .7), ("Vein", "venous", 1.), ("Portal vein", "venous", .8))), ("liver L", 7, (("Artery", "arterial", .7), ("Vein", "venous", 1.), ("Portal vein", "venous", .8))), ("spleen", 6, (("Artery", "arterial", .8), ("Portal vein", "venous", .8))),
                             ("kidney R", 6, (("Artery", "arterial", .7), ("Vein", "venous", .8), ("Ureter", "excretory", 1.))), ("kidney L", 6, (("Artery", "arterial", .7), ("Vein", "venous", .8), ("Ureter", "excretory", 1.)))]
                            + [(f"lung {j+1}", 7, (("Pulmonary artery", "venous", .62), ("Pulmonary vein", "arterial", .62))) for j in range(7)]):
        cloud = inner(org, .010)
        for k, (tn, s, f) in enumerate(items):
            if (tn, org) not in ends: 
                if tn != "Portal vein": continue
                ends[(tn, org)] = (trees[3].pts[0], .03)
            h, r = ends[(tn, org)]; q = cloud[k::len(items)]
            m = [sweep(p, rr, 4) for p, rr in bisect_tree(q, h, min(r*f, .024), lev)]; n += len(m)
            if m: parts.add(f"{T.title(org)} · {tn.lower()} branches", s, {"arterial": "arterial wall", "venous": "venous wall", "excretory": "excretory pale"}[s], T.merge(m), "inner_tree")
    for j in range(7):                      # parabronchi: parallel one-way air tubes
        q = inner(f"lung {j+1}", .012); z0, z1 = np.quantile(q[:, 2], [.06, .94]); c = q.mean(0); m = []; rng = q[np.abs(q[:, 2] - c[2]) < .03]
        g = np.unique(np.round((rng[:, :2] - c[:2])/.034).astype(int), axis=0)
        for u in g[:40]:
            x = c[:2] + u*.034; zs = np.linspace(z0, z1, 7); s = np.interp(zs, [z0, c[2], z1], [.45, 1, .45]); m.append(sweep(np.column_stack((c[0] + (x[0]-c[0])*s, c[1] + (x[1]-c[1])*s, zs)), .0085, 6))
        parts.add(f"Lung {j+1} air tubes", "respiratory", "airway wall", T.merge(m), "parabronchi")
    # coronary vessels over the ventricle surface
    for nm, org in (("Left", "left ventricle"), ("Right", "right ventricle")):
        i = [o["name"] for o in K.O].index(org); q = own[org]; f = K.field(i, q[:, None], extra)[:, 0]; q = q[(f > -.034) & (f < -.012)]; c = q.mean(0); top = q[q[:, 2].argmax()]; m = []
        for k in range(7):
            a = k*TAU/7; d = np.array([np.cos(a), np.sin(a), 0]); ang = np.linspace(.15, 2.5, 12); tr = []
            for t in ang:
                w = np.array([d[0]*np.sin(t), d[1]*np.sin(t), np.cos(t)]); s = (q - c); proj = s @ w; perp = np.linalg.norm(s - proj[:, None]*w, axis=1); tr.append(q[(perp + (proj < 0)*9).argmin()])
            tr = smooth(np.array(tr), 1); tr = .25*np.vstack((tr[:1], tr[:-1])) + .5*tr + .25*np.vstack((tr[1:], tr[-1:])); m.append(sweep(tr, np.linspace(.0075, .0025, len(tr)), 6))
        parts.add(f"{nm} coronary arteries", "heart", "arterial wall", T.merge(m), "coronary")
    rep["inner_branches"] = n


def chest_valves(parts, own, near, R, b):
    LV, RV, LA, RA = (own[n] for n in ("left ventricle", "right ventricle", "left atrium", "right atrium")); H = []
    def between(nm, A, B, r, info="valve"):
        p = near(A, B.mean(0)); q = near(B, p); u = unit(B.mean(0) - A.mean(0)); e = unit(np.cross(u, [0, 0, 1.] if abs(u[2]) < .9 else [1., 0, 0])); H.append((nm, ((p+q)/2, e, np.cross(u, e)), r, info))
    between("Mitral valve", LA, LV, .062); between("Tricuspid valve", RA, RV, .062)
    p = R["aorta"][0]; u = unit(p[3] - p[0]); e = unit(np.cross(u, [1., 0, 0])); H.append(("Aortic valve", (p[1], e, np.cross(u, e)), b["r_aorta_lumen"]*.98, "valve")); T.heart_details(parts, H)


# ---- audits ---------------------------------------------------------------------------------
def audit(m, log=print, joined_extra=()):
    b, R, K, parts, rep = m["b"], m["R"], m["K"], m["parts"], m["rep"]; out = {}
    # 1. organs: solved size, exclusive space
    n = {k: v for k, v in rep.items() if isinstance(v, dict) and "target_L" in v}; err = {k: v["mesh_L"]/v["target_L"] - 1 for k, v in n.items()}
    out["organ_volume"] = dict(count=len(n), worst=max(err, key=lambda k: abs(err[k])), worst_error=max(err.values(), key=abs), median_abs_error=float(np.median(np.abs(list(err.values())))))
    rng = np.random.default_rng(5); q = np.stack((rng.uniform(-1.1, 1.1, 260000), rng.uniform(-1., 1., 260000), rng.uniform(2.5, 9.6, 260000)), 1).astype(np.float32); q = q[O.coelom_field(q) < 0]; hit = np.zeros(len(q), int)
    cap = np.zeros(len(q), int)
    for i in range(len(K.O)):
        lo, hi = K.bbox(i); s = np.all((q > lo) & (q < hi), 1); hit[s] += K.field(i, q[s][:, None], m["extra"])[:, 0] < 0
    fx = O.fixed_field(R, q) < 0; ex = m["extra"](q) < 0
    out["exclusive_space"] = dict(samples=len(q), in_two_organs=int((hit > 1).sum()), organ_and_fixed_part=int(((hit > 0) & fx).sum()), organ_and_vessel=int(((hit > 0) & ex).sum()), filled_fraction=float(((hit > 0) | fx | ex).mean()))
    # 2. vessels against vessels and fixed parts, joins excluded
    tub = [(t.name, n, p, np.asarray(r)) for t, n, p, r in m["routed"]]; bad = []; worst = 9.
    for (ta, na, pa, ra), (tc, nc, pc, rc) in itertools.combinations(tub, 2):
        if ta == tc or np.any(pa.max(0) + .1 < pc.min(0)) or np.any(pc.max(0) + .1 < pa.min(0)): continue
        d = np.linalg.norm(pa[:, None] - pc[None], axis=-1) - ra[:, None] - rc[None]; v = float(d.min()); worst = min(worst, v)
        if v < 0: bad.append((na, nc, round(v, 4)))
    out["vessel_vessel"] = dict(pairs_overlapping=len(bad), deepest_m=worst, list=bad[:40])
    fixed = {k: v for k, v in R.items() if isinstance(v, tuple)}; badf = []; related = RELATED
    for ta, na, pa, ra in tub:
        for k, (pc, rc, _) in fixed.items():
            if k.startswith(related.get(ta, ("~",))) if related.get(ta) else False: continue
            if np.any(pa.max(0) + .2 < pc.min(0)) or np.any(pc.max(0) + .2 < pa.min(0)): continue
            v = float((line_field(pa.astype(np.float32), pc, rc) - ra).min())
            if v < -.002: badf.append((na, k, round(v, 4)))
    out["vessel_fixed"] = dict(pairs_overlapping=len(badf), list=badf[:40])
    ff = []; skip = lambda a, c: a.split(".")[0].rstrip("0123456789") + "|" + c.split(".")[0].rstrip("0123456789")
    joined = {"socket|girdle", "girdle|socket", "ilium|socket", "socket|ilium", "ilium|column", "column|ilium", "girdle|girdle", "girdle|ilium", "ilium|girdle", "radial nerve|limb nerve root", "nerve ring link|limb nerve root", "limb nerve root|nerve ring link", "nerve ring link|nerve ring", "limb artery root|arterial ring", "colon|rectum", "aorta|carotid", "aorta|arterial ring", "cava|venous ring",
              "socket|limb artery root", "socket|limb vein root", "socket|limb nerve root", "socket|hydraulic root", "hip levator|hip levator", "hip depressor|hip depressor"}
    joined = joined | set(joined_extra)
    # the socket is a bowl, not a ball: test vessel roots against the real bone behind the rim
    h = P.limb_center(0.); ax = P.limb_frame(np.array([0.]))[0][0]; bowl = 9.
    for k in ("limb artery root0", "limb vein root0", "limb nerve root0", "hydraulic root0"):
        q, r, _ = R[k]; q = resample(q, 80) @ rotz(P.ANG[0]); r = np.interp(np.linspace(0, 1, 80), np.linspace(0, 1, len(R[k][0])), r); a = (q - h) @ ax; v = np.linalg.norm(q - h, axis=1) - .178 - r; bowl = min(bowl, float(v[a < -.02].min()))
    out["vessel_root_to_socket_bone_m"] = bowl
    for (a, (pa, ra, sa)), (c, (pc, rc, sc)) in itertools.combinations(fixed.items(), 2):
        if skip(a, c) in joined or np.any(pa.max(0) + .2 < pc.min(0)) or np.any(pc.max(0) + .2 < pa.min(0)): continue
        v = float((line_field(resample(pa, 60).astype(np.float32), pc, rc) - np.interp(np.linspace(0, 1, 60), np.linspace(0, 1, len(pa)), np.broadcast_to(ra, (len(pa),)))).min())
        if v < -.004: ff.append((a, c, round(v, 4)))
    out["fixed_fixed"] = dict(pairs_overlapping=len(ff), list=ff[:80])
    # 3. everything stays under the skin
    worst = (-9, ""); 
    for p in parts:
        if p["group"] == "body" and p["system"] != "skin":
            v = float(T.outer_skin(p["v"][::7]).max()); worst = max(worst, (v, p["name"]))
    out["deepest_protrusion_m"] = worst
    t = np.linspace(.0, 1, 200); c0 = P.limb_center(t) @ rotz(P.ANG[0]).T; c1 = P.limb_center(t) @ rotz(P.ANG[1]).T; d = np.linalg.norm(c0[:, None] - c1[None], axis=-1) - P.limb_radius(t)[:, None] - P.limb_radius(t)[None]
    out["limb_root_clearance_m"] = float(d.min()); out["limb_section_clearance_m"], out["limb_section_worst"] = L.section_audit()
    return out


def mass_budget(m):
    """Mass, centre of mass and tissue fractions from closed meshes; nested contents counted once."""
    parts = m["parts"]; rows = {}; com = np.zeros(3); tot = 0
    def put(kind, vol, rho, c, mult=1):
        nonlocal tot, com
        w = vol*rho; rows[kind] = rows.get(kind, 0) + w*mult; tot += w*mult; com += w*mult*np.asarray(c)
    kind = lambda p: "heart" if p["system"] == "heart" else "muscle" if "muscle" in p["material"] else "gas" if p["material"] == "gas" else p["system"]
    h = .03; g, lo, n = grid([-1.5, -1.5, 2.2], [1.5, 1.5, 10.1], h); f = T.outer_skin(g); x, y, z = np.moveaxis(g, -1, 0); trunk = (f < 0) & (np.hypot(x, y) < 1.27); used = 0; cz = float(z[trunk].mean()); V = trunk.sum()*h**3
    dep = -P.trunk_field(g); lay = {}; pr = 0; s = P.wall_scale(np.clip(z, P.Z0, P.Z1))
    for (nm, _), D in zip(P.LAYERS[:2], P.DEPTH): k = trunk & (dep > pr*s) & (dep <= D*s); lay[nm] = k.sum()*h**3; pr = D
    for nm, v in lay.items(): put("skin", v, 1100, (0, 0, cz)); used += v
    shells = {"Skin of the trunk"}; limbvol = 0
    for p in parts:
        if p["name"] in shells or p["name"].endswith(("skin of the limb",)): continue
        v = volume(p["v"].astype(float), p["f"]); q = p["v"].mean(0); rho = RHO.get(p["material"], 1050); nested = p["nested"] or p["info"] in ("marrow", "inner_tree", "parabronchi", "coronary", "iris")
        if p["group"] == "body":
            if nested:
                par = p["name"].removesuffix(" contents"); host = next((RHO.get(o["material"], 1050) for o in parts if o["name"] == par), 1050 if p["info"] != "marrow" else 1800) if p["nested"] else (1800 if p["info"] == "marrow" else None)
                if host is None: continue
                put(kind(p), v, rho - host, q)
                if kind(p) == "gas": pass
            else: put(kind(p), v, rho, q); used += v
        else:
            if p["name"] == "Skin of the limb": pass
            if nested and p["info"] != "marrow": continue
            put("limbs", v, (rho - 1800) if p["info"] == "marrow" else rho, (0, 0, q[2]), 7); limbvol += 0 if p["info"] == "marrow" else v
    cav = sum(v["lumen_L"]*1e-3 for k, v in m["rep"].items() if isinstance(v, dict) and "lumen_L" in v and next((o["lumen"] for o in m["K"].O if o["name"] == k), "") == "gas")
    put("gas", cav, 1.1, (0, 0, 6.6)); used += cav
    put("connective tissue and small vessels", max(V - used, 0), 1040, (0, 0, cz))
    t = np.linspace(.17, 1, 300); lv = np.trapezoid(np.pi*P.limb_radius(t)**2, t)*length(P.limb_center(np.linspace(0, 1, 300))) + np.pi*.352**2*.235 + 7*.01326
    put("limbs", max(lv - limbvol, 0), 1040, (0, 0, 1.0), 7)
    m['gas_L'] = cav*1e3
    return dict(total_kg=float(tot), gas_in_sacs_L=float(cav*1e3), com_m=(com/tot).tolist(), by_system_kg={k: float(v) for k, v in sorted(rows.items(), key=lambda r: -r[1])}, trunk_volume_m3=float(V), limb_volume_each_m3=float(lv), trunk_named_fraction=float(used/V))
