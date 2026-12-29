"""Trunk tubes with layered walls, and the valves that belong to them."""
import numpy as np
from heptapod.genesis55 import plan as P, organs as O, trunk as T
from heptapod.genesis55.build import pretty, INFO as ROUTE_INFO, SYS
from heptapod.genesis55.core import TAU, resample, smooth, unit, length, sweep, frames, ellipsoid
from heptapod.genesis56 import trees as F, tubes as W
from heptapod.genesis56.valves import on_path, shell
from heptapod.genesis56.detail import KIND, FLUID, kPa


def prof(p, r, n): return resample(p, n), np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(p)), np.broadcast_to(r, (len(p),)))


def build(B):
    big(B); routed(B); air(B); food(B); ring_tubes(B); B.log("tubes and valves done")


def big(B):
    V, m = B.V, B.b["map_Pa"]
    for key, nm, kind, sy, fluid, info, wall in (("aorta", "Aorta", "artery", "arterial", "oxygenated blood", "aorta", .20), ("carotid", "Crown artery", "artery", "arterial", "oxygenated blood", "carotid", .20), ("cava.lower", "Lower great vein", "vein", "venous", "deoxygenated blood", "cava", .085), ("cava.upper", "Upper great vein", "vein", "venous", "deoxygenated blood", "cava", .09), ("arterial ring", "Pelvic arterial ring", "artery", "arterial", "oxygenated blood", "pelvic_ring", .20), ("venous ring", "Pelvic venous ring", "vein", "venous", "deoxygenated blood", "pelvic_ring", .09)):
        p, r, _ = B.R[key]; q, rr = prof(p, r, max(14, int(length(p)/.05))); W.layered(B.P, nm, sy, kind, q, rr, wall*float(np.max(rr)), fluid, info, sides=14, taper_wall=True)
        q, rr = prof(p, r, max(20, int(length(p)/.02)))
        B.F.add(f"{nm} wall feeders", "arterial", "arterial wall", "wall_feeders", W.wall_feeders(q, rr, .055)); B.F.add(f"{nm} wall nerves", "nervous", "nerve", "wall_feeders", W.wall_feeders(q, rr + .0012, .080, .0006, 5))
        if kind == "artery": B.F.add(f"{nm} muscle spirals", "arterial", "muscle", "spiral", W.spirals(q, rr, .050, 3, .0011))
    for j in range(7):
        for key, nm, kind, sy, fluid, wall in (("radial artery", "Radial artery", "artery", "arterial", "oxygenated blood", .20), ("radial vein", "Radial vein", "vein", "venous", "deoxygenated blood", .10)):
            p, r, _ = B.R[f"{key}{j}"]; W.layered(B.P, f"{nm} {j+1}", sy, kind, resample(p, 48), r, wall*r, fluid, "radial_vessel", sides=9)
            if kind == "vein":
                for k, s in enumerate(np.linspace(.08, .94, 9)): c, u, _ = on_path(p, s); up = u if u[2] > 0 else -u; V.passive(f"Radial vein {j+1} valve {k+1}", "venous", c, up, r*.88, 9*kPa, bulge=False, where="radial vein")
        for key, nm, kind, sy, fluid, wall, info in (("limb artery root", "Limb artery root", "artery", "arterial", "oxygenated blood", .30, "limb_artery"), ("limb vein root", "Limb vein root", "vein", "venous", "deoxygenated blood", .16, "limb_vein"), ("hydraulic root", "Hydraulic root", "fluid", "hydraulic", "hydraulic fluid", .25, "hydraulic_line")):
            p, r, _ = B.R[f"{key}{j}"]; q, rr = prof(p, r, 16); W.layered(B.P, f"{nm} {j+1}", sy, kind, q, rr, wall*float(rr.max()), fluid, info, sides=11)
        p, r, _ = B.R[f"limb artery root{j}"]; c, u, _ = on_path(p, .80); V.active(f"Leg {j+1} artery sphincter", "arterial", c, -u, float(np.min(r))*.95, 62*kPa, where="pelvis"); p, r, _ = B.R[f"limb vein root{j}"]; c, u, _ = on_path(p, .55); V.active(f"Leg {j+1} vein sphincter", "venous", c, u, float(np.min(r))*.95, 20*kPa, where="pelvis")
        h = B.own[f"limb heart {j+1}"]; hc = h.mean(0); e = p[-1]; g = h[np.linalg.norm(h - e, axis=1).argmin()]; B.F.add(f"Limb heart {j+1} inlet", "venous", "venous wall", "limb_heart", F.polyline(resample(np.array([e, g, g*.6+hc*.4]), 6), .019)); V.passive(f"Limb heart {j+1} inlet valve", "heart", (e+g)/2, hc - e, .0165, 24*kPa, n=3, where="limb heart")
        ring = B.R["venous ring"][0]; o = ring[np.linalg.norm(ring - hc, axis=1).argmin()]; g = h[np.linalg.norm(h - o, axis=1).argmin()]; B.F.add(f"Limb heart {j+1} outlet", "venous", "venous wall", "limb_heart", F.polyline(resample(np.array([g*.6+hc*.4, g, o]), 6), .019)); V.passive(f"Limb heart {j+1} outlet valve", "heart", (o+g)/2, o - hc, .0165, 36*kPa, n=3, where="limb heart")
        hb = B.own[f"hydraulic bladder {(j-1) % 7+1}"]; p, r, _ = B.R[f"hydraulic root{j}"]; e = p[-1]; g = hb[np.linalg.norm(hb - e, axis=1).argmin()]; B.F.add(f"Pressure bladder {(j-1) % 7+1} neck", "hydraulic", "hydraulic wall", "hydraulic_line", F.polyline(resample(np.array([hb.mean(0)*.4+g*.6, g, e]), 6), .0125)); V.active(f"Pressure bladder {(j-1) % 7+1} outlet gate", "hydraulic", (e+g)/2, e - g, .0110, 150*kPa, smooth=False, where="pressure bladder")
        cc = hb.mean(0); a = np.linspace(-1.25, 1.25, 15); rad = np.quantile(np.linalg.norm(hb - cc, axis=1), .985) + .004; th = []
        for w in np.arange(12)*TAU/12: th.append(F.polyline(cc + rad*np.stack((np.cos(a)*np.cos(w), np.cos(a)*np.sin(w), np.sin(a)), 1), .0022))
        for f in np.linspace(-1.05, 1.05, 9): w = np.linspace(0, TAU, 25); th.append(F.polyline(cc + rad*np.stack((np.cos(f)*np.cos(w), np.cos(f)*np.sin(w), np.full(25, np.sin(f))), 1), .0020))
        B.F.add(f"Pressure bladder {(j-1) % 7+1} squeeze muscle", "hydraulic", "muscle", "bladder_muscle", F.join(th))
    p, r, _ = B.R["cava.lower"]
    for k, s in enumerate((.10, .30, .50, .70, .88)): c, u, i = on_path(p, s); V.passive(f"Lower great vein valve {k+1}", "venous", c, u, float(np.interp(i, np.linspace(0, 1, len(r)), r))*.88, 11*kPa, n=3, where="great vein")
    c, u, i = on_path(p, .955); V.active("Great vein gate at the heart", "venous", c, u, float(r[-1])*.95, 12*kPa, rings=4, where="great vein"); p, r, _ = B.R["cava.upper"]; c, u, _ = on_path(p, .90); V.passive("Upper great vein valve", "venous", c, u, float(np.max(r))*.86, 6*kPa, n=2, where="great vein")
    p, r, _ = B.R["carotid"]; c, u, _ = on_path(p, .30); V.active("Crown artery gate", "arterial", c, u, float(np.max(r))*.95, 40*kPa, where="crown artery"); p, r, _ = B.R["aorta"]; c, u, _ = on_path(p, .03); V.passive("Aortic pocket valve", "heart", c, u, B.b["r_aorta_lumen"]*.96, m, n=3, where="heart")


def routed(B):
    V, m = B.V, B.b["map_Pa"]
    for t, n, p, r in B.m["routed"]:
        nm = pretty(n); s = SYS.get(t.system, t.system)
        if t.system == "nervous": B.F.add(nm + " side twigs", "nervous", "nerve", "organ_nerve", W.wall_feeders(p, np.asarray(r), .09, .0006, len(n))); continue
        kind = KIND[t.name]; rm = float(np.max(r)); wall = {"artery": .20, "vein": .12, "ink": .36, "fluid": .30, "urinary": .34, "airway": .18, "lymph": .25}[kind]*rm; k = max(7, int(length(p)/.045)); q, rr = prof(p, r, k); fl = FLUID.get(t.system); fl = "bile" if t.name in ("Bile duct", "Hepatic duct") else fl
        W.layered(B.P, nm, s, kind, q, rr, wall, fl, ROUTE_INFO[t.name], sides=9 if rm < .02 else 12, taper_wall=True)
        if kind in ("artery", "ink", "urinary") and rm > .008: B.F.add(nm + " muscle spirals", s, "muscle", "spiral", W.spirals(p, np.asarray(r), max(.022, rm*1.3), 2, .0007))
        if rm > .015: B.F.add(nm + " wall feeders", "arterial", "arterial wall", "wall_feeders", W.wall_feeders(p, np.asarray(r), .06, .0006, len(n)))
        L_ = length(p); a = lambda x: on_path(p, x); rad = lambda x: float(np.interp(x, np.linspace(0, 1, len(r)), r))
        # edges run from the organ to the parent vessel
        if t.name == "Artery": c, u, i = a(.72 if L_ > .15 else .55); V.active(nm + " gate", "arterial", c, -u, rad(i)*.96, 45*kPa, where="organ artery")
        elif t.name in ("Vein", "Radial vein root"):
            for x in ((.35, .85) if L_ > .30 else (.65,)): c, u, i = a(x); V.passive(f"{nm} valve {x:.2f}", "venous", c, u, rad(i)*.86, 9*kPa, n=2, where="organ vein")
            if "iver" in n: c, u, i = a(.12); V.active(nm + " gate", "venous", c, u, rad(i)*.96, 6*kPa, where="liver vein")
        elif t.name == "Portal vein" and "ntestine" in n: c, u, i = a(.5); V.active(nm + " gate", "venous", c, u, rad(i)*.96, 6*kPa, where="portal vein")
        elif t.name == "Lymph trunk":
            for x in np.arange(.12, .97, .16): c, u, i = a(x); V.passive(f"{nm} valve {x:.2f}", "immune", c, u, rad(i)*.72, 3*kPa, bulge=False, where="lymph trunk")
        elif t.name == "Ureter": c, u, i = a(.95); V.passive(nm + " flap", "excretory", c, u, rad(i)*.62, 8*kPa, bulge=False, where="bladder inlet")
        elif t.name == "Urethra": c, u, i = a(.10); V.active("Inner bladder sphincter", "excretory", c, u, rad(i)*.95, 9*kPa, rings=4, where="bladder outlet"); c, u, i = a(.88); V.active("Outer urinary sphincter", "excretory", c, u, rad(i)*.95, 14*kPa, smooth=False, where="opening")
        elif t.name == "Gonoduct": c, u, i = a(.85); V.active(nm + " sphincter", "reproductive", c, u, rad(i)*.95, 8*kPa, where="opening")
        elif t.name in ("Bile duct", "Hepatic duct"): c, u, i = a(.35); V.passive(nm + " fold valve", "digestive", c, u, rad(i)*.62, 3*kPa, bulge=False, where="bile duct"); c, u, i = a(.90); V.active(nm + " sphincter", "digestive", c, u, rad(i)*.95, 4*kPa, where="bile duct")
        elif t.name in ("Ink supply", "Mucus duct"): c, u, i = a(.5); V.passive(nm + " check valve", "ink", c, u, rad(i)*.60, 12*kPa, bulge=False, where="ink gland outlet")
        elif t.name == "Ink main": c, u, i = a(.86); V.active(nm + " gate", "ink", c, -u, rad(i)*.96, 25*kPa, smooth=False, where="ink sac outlet"); c, u, i = a(.40); V.passive(nm + " check valve", "ink", c, -u, rad(i)*.60, 25*kPa, bulge=False, where="ink main")
        elif t.name == "Ink leg link": c, u, i = a(.75); V.active(nm + " reservoir gate", "ink", c, -u, rad(i)*.96, 30*kPa, smooth=False, where="ink reservoir outlet")
        elif t.name == "Hydraulic balance line": c, u, i = a(.22); V.active(nm + " gate", "hydraulic", c, u, rad(i)*.96, 150*kPa, smooth=False, where="balance line"); c, u, i = a(.78); V.passive(nm + " check valve", "hydraulic", c, u, rad(i)*.64, 150*kPa, n=3, bulge=False, where="balance line")
        elif t.name == "Voice feed": c, u, i = a(.35); V.passive(nm + " flap", "vocal", c, u, rad(i)*.80, 2*kPa, n=2, bulge=False, where="voice feed"); c, u, i = a(.75); V.active(nm + " gate", "vocal", c, u, rad(i)*.96, 3*kPa, smooth=False, where="voice feed")
        elif t.name == "Pulmonary vein": c, u, i = a(.90); V.passive(nm + " valve", "arterial", c, u, rad(i)*.84, 3*kPa, n=2, where="lung vein")
        elif t.name == "Pulmonary artery": c, u, i = a(.40); V.active(nm + " gate", "venous", c, -u, rad(i)*.96, 4*kPa, where="lung artery")
    e = B.edges[("Pulmonary artery", "lung 7")]; c, u, _ = on_path(e[0], .97); V.passive("Lung artery pocket valve", "heart", c, -u, float(e[1][-1])*.84, 4*kPa, n=3, where="heart")
    # ink sac lining, ejector muscle and reservoirs
    for n, lev in [("ink sac", 9)] + [(f"ink reservoir {j+1}", 6) for j in range(7)]:
        c = B.cloud(n, 3000 if n == "ink sac" else 700, -.0016, .0002); cc = c.mean(0); z = c[:, 2]; th = []
        for h in np.linspace(z.min()+.006, z.max()-.006, 13 if n == "ink sac" else 7):
            w = c[np.abs(z-h) < .012 if n == "ink sac" else np.abs(z-h) < .010]; a = np.arctan2(w[:, 1]-cc[1], w[:, 0]-cc[0])
            if len(w) > 24:
                g = np.linspace(-np.pi, np.pi, 25); o = np.argsort(a); rr = np.interp(g, a[o], np.hypot(w[:, 0]-cc[0], w[:, 1]-cc[1])[o], period=TAU); rr = (np.roll(rr[:-1], 1)+rr[:-1]*2+np.roll(rr[:-1], -1))/4; rr = np.r_[rr, rr[0]]; th.append(F.polyline(np.stack((cc[0]+rr*np.cos(g), cc[1]+rr*np.sin(g), np.full(25, h)), 1), .0024))
        if th: B.F.add(f"{T.title(n)} ejector rings", "ink", "muscle", "ink_ejector", F.join(th))
        w = B.m["rep"][n]["wall_m"]; q = B.cloud(n, 1500, -1.5*w, -.85*w); B.F.add(f"{T.title(n)} lining folds", "ink", "ink wall", "ink_lining", F.snap(F.grow(q, q[0], .0022, lev, seed=5, rmin=3e-4), q, .02))


def air(B):
    V = B.V
    for j in range(7):
        a = O.MID[j]
        for nm, z, sg in (("Intake", 6.16, 1), ("Exhaust", 7.745, -1)):
            th = O.wall_angle(a, z); p = P.on_wall(th, z, np.linspace(.001, .27, 14)); u = unit(p[-1]-p[0]); W.layered(B.P, f"{nm} airway {j+1}", "respiratory", "airway", p, .0285, .0060, None, "airway", sides=14)
            V.active(f"{nm} pore {j+1} iris", "respiratory", P.on_wall(th, z, .046), u, .0290, 6*kPa, rings=4, dilators=10, smooth=False, where="breathing pore"); V.passive(f"{nm} airway {j+1} flap", "respiratory", P.on_wall(th, z, .150), sg*u, .0222, 3*kPa, n=3, bulge=False, where="breathing pore"); V.active(f"{nm} airway {j+1} inner gate", "respiratory", P.on_wall(th, z, .215), u, .0290, 3*kPa, where="air sac mouth")
            hairs = []; t, e1, e2 = frames(p)
            for i in range(2, 8):
                for k in range(9): w = k*TAU/9 + i*.35; d = np.cos(w)*e1[i]+np.sin(w)*e2[i]; hairs.append(F.polyline(np.array([p[i]+d*.0222, p[i]+d*.0135 - sg*u*.004]), .0005))
            B.F.add(f"{nm} airway {j+1} filter hairs", "respiratory", "hair", "filter_hairs", F.join(hairs)); B.F.add(f"{nm} airway {j+1} muscle spirals", "respiratory", "muscle", "spiral", W.spirals(p, .0287, .024, 2, .0010))
    # voice: trachea with coats, folds keep V55 shape and get their own muscles and gates
    tr = np.array([[0., -.02, z] for z in np.linspace(7.60, 8.30, 24)]); W.layered(B.P, "Trachea", "vocal", "airway", tr, .0570, .0080, None, "trachea", sides=18); B.F.add("Trachea muscle spirals", "vocal", "muscle", "spiral", W.spirals(tr, .0575, .035, 3, .0011)); c = B.own["voice chest"].mean(0); nk = resample(np.array([c, c*.5 + tr[0]*.5, tr[0]]), 6); W.layered(B.P, "Voice chest neck", "vocal", "airway", nk, .0520, .0070, None, "trachea", sides=16)
    V.active("Main voice gate", "vocal", [0, -.02, 7.70], [0, 0, 1.], .0570, 4*kPa, rings=4, dilators=10, smooth=False, where="voice tube"); V.active("Upper voice gate", "vocal", [0, -.02, 8.24], [0, 0, 1.], .0570, 4*kPa, rings=3, dilators=8, smooth=False, where="voice tube"); V.passive("Voice backflow flap", "vocal", [0, -.02, 7.95], [0, 0, 1.], .0480, 2*kPa, n=3, bulge=False, where="voice tube")
    for s in (-1, 1):
        sd = "left" if s < 0 else "right"; th = O.wall_angle(P.ANG[0]+s*.30, 8.36); p = resample(smooth(np.array([[0, -.02, 8.26], [s*.03, -.10, 8.34], P.on_wall(th, 8.36, .22), P.on_wall(th, 8.36, .001)]), 3), 16); W.layered(B.P, f"Voice outlet {sd}", "vocal", "airway", p, .0370, .0065, None, "voice_outlet", sides=14); c, u, _ = on_path(p, .93); V.active(f"Voice outlet {sd} lips", "vocal", c, u, .0370, 4*kPa, rings=4, dilators=10, smooth=False, where="voice opening"); c, u, _ = on_path(p, .55); V.passive(f"Voice outlet {sd} flap", "vocal", c, u, .0300, 2*kPa, n=2, bulge=False, where="voice opening")
        q = B.own["resonator L" if s < 0 else "resonator R"]; g = q[np.linalg.norm(q - [0, -.02, 8.12], axis=1).argmin()]; c = np.array([s*.040, -.02, 8.13]); V.active(f"Resonator {sd} neck gate", "vocal", (c+g)/2, g - c, .0200, 3*kPa, smooth=False, where="resonator")
        for k, (z, dz) in enumerate(((7.86, .016), (8.05, .012))):
            for y in np.linspace(-.030, .030, 4): B.P.add(f"Fold muscle {'lower' if k == 0 else 'upper'} {sd} {int((y+.03)*50)+1}", "vocal", "muscle", sweep(np.array([[s*.022, -.02+y, z-.004], [s*.036, -.02+y, z-dz*.6], [s*.0485, -.02+y*1.05, z-dz]]), np.array([.0025, .0050, .0025]), 6), "fold_muscle")
            fd = next(p["v"].astype(float) for p in B.P if p["name"] == f"Vocal fold {'lower' if k == 0 else 'upper'} {sd}"); root, r, _ = B.tap("nervous", fd, .0022); B.F.add(f"Vocal fold nerves {'lower' if k == 0 else 'upper'} {sd}", "nervous", "nerve", "organ_nerve", F.grow(fd, root, r, 7, seed=k, stem=[root*.5+fd.mean(0)*.5], rmin=1e-4)); root, r, _ = B.tap("arterial", fd, .0020); B.F.add(f"Vocal fold vessels {'lower' if k == 0 else 'upper'} {sd}", "arterial", "arterial wall", "fine_artery", F.grow(fd, root, r, 7, seed=k+5, stem=[root*.5+fd.mean(0)*.5], rmin=1e-4))


def food(B):
    V = B.V; e = resample(B.R["esophagus"][0], 54); W.layered(B.P, "Esophagus", "digestive", "gut", e, .0500, .0185, "digestive contents", "esophagus", sides=16); B.F.add("Esophagus muscle spirals", "digestive", "muscle", "spiral", W.spirals(e, .0502, .045, 4, .0013)); B.F.add("Esophagus nerve net", "nervous", "nerve", "gut_nerves", W.gut_nerves(e, .0455, .10)); B.F.add("Esophagus wall vessels", "arterial", "arterial wall", "wall_feeders", W.wall_feeders(e, .0505, .06))
    for nm, s, dp in (("Upper throat ring", .04, 8), ("Lower throat ring", .95, 6)): c, u, _ = on_path(e, s); V.active(nm, "digestive", c, u, .0500, dp*kPa, rings=4, dilators=0, where="throat")
    st, cr = B.own["stomach"], B.own["crop"]; a = st[np.linalg.norm(st - cr.mean(0), axis=1).argmin()]; d = cr[np.linalg.norm(cr - a, axis=1).argmin()]; V.active("Crop outlet ring", "digestive", (a+d)/2, a-d, .0350, 6*kPa, rings=3, dilators=0, where="stomach inlet")
    for key, nm, info, dp in (("Pylorus", "Pylorus", "pylorus", 12), ("Ileocolic valve", "Terminal ileum", "colon", 8)):
        p, r = B.m["link"][key]; q = resample(p, max(8, int(length(p)/.035))); W.layered(B.P, nm, "digestive", "gut", q, r, .0110, "digestive contents", info, sides=12); B.F.add(nm + " muscle spirals", "digestive", "muscle", "spiral", W.spirals(q, r, .035, 3, .0010)); c, u, _ = on_path(q, .5 if key == "Pylorus" else .93); V.active(nm + " ring", "digestive", c, u, r*.97, dp*kPa, rings=4, dilators=0, where="gut"); c, u, _ = on_path(q, .75 if key == "Pylorus" else .985); V.passive(nm + " lip valve", "digestive", c, u, r*.66, 4*kPa, n=2, bulge=False, where="gut")
    q = resample(B.R["colon"][0], 150); s = np.arange(150); ro = B.b["r_col_out"]*(.93 + .07*np.abs(np.sin(s*np.pi/7.5))**.6); W.layered(B.P, "Colon", "digestive", "gut", q, ro, .0110, "digestive contents", "colon", sides=14); t, n, b = frames(q)
    for k in range(3): a = k*TAU/3; B.P.add(f"Colon muscle band {k+1}", "digestive", "muscle light", sweep(q + (ro-.001)[:, None]*(np.cos(a)*n + np.sin(a)*b), .005, 5), "colon")
    folds = []
    for i in range(4, 146, 7):
        for k in range(3): w = k*TAU/3 + np.linspace(.12, 1.95, 7); folds.append(F.polyline(q[i] + (ro[i]-.013)*(1-.14*np.sin(np.linspace(0, np.pi, 7)))[:, None]*(np.cos(w)[:, None]*n[i] + np.sin(w)[:, None]*b[i]), .0032))
    B.F.add("Colon half-moon folds", "digestive", "mucosa", "gut_folds", F.join(folds)); B.F.add("Colon nerve net", "nervous", "nerve", "gut_nerves", W.gut_nerves(q, ro-.004, .16)); B.F.add("Colon wall arteries", "arterial", "arterial wall", "wall_feeders", W.wall_feeders(q, ro, .07, .0011, 2)); B.F.add("Colon wall veins", "venous", "portal wall", "wall_feeders", W.wall_feeders(q, ro+.001, .07, .0012, 9)); c, u, _ = on_path(q, .97); V.active("Colon outlet ring", "digestive", c, u, .0780, 5*kPa, rings=3, dilators=0, where="gut")
    p = B.R["rectum"][0]; q = resample(p, 22); W.layered(B.P, "Rectum", "digestive", "gut", q, np.linspace(.055, .046, 22), .0130, "digestive contents", "colon", sides=14); c, u, _ = on_path(q, .78); V.active("Inner anal sphincter", "digestive", c, u, .0480, 10*kPa, rings=4, dilators=0, where="opening"); c, u, _ = on_path(q, .925); V.active("Outer anal sphincter", "digestive", c, u, .0480, 16*kPa, rings=4, dilators=8, smooth=False, where="opening")
    for k in range(3): c, u, _ = on_path(q, .25+.2*k); V.passive(f"Rectal fold valve {k+1}", "digestive", c, u, .0380, 2*kPa, n=2, bulge=False, mat="mucosa", where="gut")
    c = B.own["bladder"]; cc = c.mean(0)


def ring_tubes(B):
    """Muscle nets of stomach, crop and urinary bladder."""
    for n, k, r in (("stomach", 17, .0040), ("crop", 13, .0028), ("bladder", 13, .0026)):
        c = B.cloud(n, 5000, -.004, .0003); cc = c.mean(0); z = c[:, 2]; th = []; g = np.linspace(-np.pi, np.pi, 33)
        for h in np.linspace(z.min()+.02, z.max()-.02, k):
            w = c[np.abs(z-h) < .014]; ct = w.mean(0) if len(w) else cc
            if len(w) < 40: continue
            a = np.arctan2(w[:, 1]-ct[1], w[:, 0]-ct[0]); o = np.argsort(a); rr = np.interp(g, a[o], np.hypot(w[:, 0]-ct[0], w[:, 1]-ct[1])[o], period=TAU)[:-1]
            for _ in range(3): rr = (np.roll(rr, 1)+2*rr+np.roll(rr, -1))/4
            rr = np.r_[rr, rr[0]]; th.append(F.polyline(np.stack((ct[0]+rr*np.cos(g), ct[1]+rr*np.sin(g), np.full(33, h)), 1), r))
        B.F.add(f"{T.title(n)} ring muscle", "excretory" if n == "bladder" else "digestive", "muscle", "organ_muscle", F.join(th))
