"""One limb with its foot, built once and instanced seven times.

The foot keeps the V43-V46 load collar, ink chamber, digit deformation, fibre tracks and
plantar vessels. Everything above the ankle is new.
"""
import numpy as np
from heptapod.anatomy import foot43
from heptapod.anatomy.digit44 import Digit
from heptapod.anatomy.fibers46 import tracks
from heptapod.physiology.vascular45 import routes
from heptapod.genesis55 import plan as P
from heptapod.genesis55.core import TAU, sweep, loft, ellipsoid, merge, smooth, resample, unit, rotz, orient, length
from heptapod.genesis55.trunk import ossicle

NSEG = 24
BONE, MARROW = .118, .062                       # radii at the hip, metres; scale with the limb
# Round conduits in the limb section: name -> (angle from dorsal in degrees, radius, tube radius) at hip scale.
CONDUITS = {
    "artery": (90, .1525, .0255), "deep vein 1": (72.5, .1515, .0155), "deep vein 2": (107.5, .1515, .0155),
    "nerve cord": (-90, .1500, .0225), "hydraulic line": (-108, .1500, .0140), "ink duct": (-73, .1470, .0100),
    "lymph duct": (-121, .1430, .0085),
    "inner stay 1": (162.5, .1650, .0385), "inner stay 2": (197.5, .1650, .0385),
    "outer stay 1": (-8.5, .1435, .0170), "outer stay 2": (8.5, .1435, .0170)}
# Muscle sectors: (name, start, end, inner radius, outer radius)
SECTORS = [("Levator, inner head right", 16, 38, .128, .232), ("Levator, outer head right", 39, 61, .128, .232),
           ("Levator, inner head left", -38, -16, .128, .232), ("Levator, outer head left", -61, -39, .128, .232),
           ("Levator, bridge", -15, 15, .1670, .232),
           ("Lateral flexor, right front", 62, 89, .1865, .232), ("Lateral flexor, right rear", 90, 118, .1865, .232),
           ("Lateral flexor, left front", -89, -62, .1800, .232), ("Lateral flexor, left rear", -118, -90, .1800, .232),
           ("Depressor, deep right", 119, 140, .128, .232), ("Depressor, deep left", -138, -127, .128, .232),
           ("Depressor, superficial right", 142, 179, .2080, .232), ("Depressor, superficial left", 181, 218, .2080, .232)]
SKINS = [("oblique", .2335, .2430), ("fascia", .2435, .2475), ("fat", .2480, .2620), ("skin", .2625, .2700)]


def line(name, t):
    a, r, _ = CONDUITS[name]
    return P.limb_point(t, np.deg2rad(a), r)


def scale(t):
    return P.limb_radius(t) / P.LIMB_R0


def sector_mesh(a0, a1, r0, r1, ts, end=.12, swell=0.):
    a = np.linspace(np.deg2rad(a0), np.deg2rad(a1), max(5, int((a1-a0)/6)+1)); rings = []
    mid = (r0+r1)/2; am = (a[0]+a[-1])/2
    for t in ts:
        e = np.clip(min(t - ts[0], ts[-1] - t) / end, 0, 1); k = .30 + .70*np.sin(e*np.pi/2)
        ri, ro = mid + (r0-mid)*k, mid + (r1-mid)*k; aa = am + (a-am)*k
        rings.append(np.vstack((P.limb_point(np.full(len(a), t), aa, ro), P.limb_point(np.full(len(a), t), aa[::-1], ri))))
    v, f = loft(np.array(rings)); return orient(v, f)


def shell(r0, r1, ts, n=28):
    a = np.arange(n)*TAU/n; q = lambda r: np.stack([P.limb_point(np.full(n, t), a, r) for t in ts])
    v1, f1 = loft(q(r1), caps=False); v2, f2 = loft(q(r0), caps=False); k = len(v1); i = np.arange(n); j = (i+1) % n; o = (len(ts)-1)*n
    rim = np.vstack((np.stack((i, k+i, k+j), 1), np.stack((i, k+j, j), 1), np.stack((o+i, k+o+j, k+o+i), 1), np.stack((o+i, o+j, k+o+j), 1)))
    return orient(np.vstack((v1, v2)), np.vstack((f1, f2[:, ::-1]+k, rim)))


def build(parts):
    G = "limb"; add = lambda *a: parts.add(*a, group=G)
    d0, n0, b0 = (x[0] for x in P.limb_frame(np.array([0.])))
    hip = P.limb_center(0.)
    add("Limb head (ball joint)", "skeleton", "bone", ellipsoid(hip, (.1265,)*3, 12, 18), "hip")
    ts = np.linspace(.050, .985, NSEG + 1)
    for k in range(NSEG):
        a, c = P.limb_center(ts[k]), P.limb_center(ts[k+1]); u = unit(c - a); L = np.linalg.norm(c - a); m = (a+c)/2; s = float(scale((ts[k]+ts[k+1])/2)); r = BONE*s
        d, n, b = (x[0] for x in P.limb_frame(np.array([(ts[k]+ts[k+1])/2])))
        body = [ossicle(m, u, r, L*.5*.86, 16)]
        # keeled processes: anchor the stays and stop the joint before it over-bends
        for sg in (-1, 1):
            q = m + r*.62*(-n*np.cos(.0) ) + sg*b*r*.30
            body.append(sweep(np.array([m - n*r*.55 + sg*b*r*.05, m - n*r*1.02 + sg*b*r*.02]), np.array([.024*s, .012*s]), 6))
        add(f"Limb ossicle {k+1}", "skeleton", "bone", merge(body), "ossicle"); add(f"Limb marrow {k+1}", "skeleton", "marrow", ellipsoid(m, (MARROW*s, MARROW*s, L*.30), 6, 10, np.stack((n, b, u), 1)), "marrow")
        j0 = c - u*L*.068; add(f"Joint cartilage {k+1}", "skeleton", "cartilage", sweep(np.array([j0, c, c + u*L*.068]), np.array([.80, .97, .80])*r, 14), "joint")
        q = np.arange(25)*TAU/24; ring = P.limb_point(np.full(25, ts[k+1]), q, BONE*1.035)
        add(f"Joint capsule {k+1}", "skeleton", "tendon", sweep(ring, np.full(25, .0035*s), 5), "capsule")
    T = np.linspace(.035, .985, 60)
    for nm, key, mat, sysn, info in (("Inner stay ligament", "inner stay", "tendon", "skeleton", "stay"), ("Outer stay ligament", "outer stay", "tendon", "skeleton", "stay_outer")):
        for i in (1, 2):
            r = CONDUITS[f"{key} {i}"][2]; w = np.minimum(1, np.minimum(T-T[0], T[-1]-T)/.05*.5 + .5); add(f"{nm} {i}", sysn, mat, sweep(line(f"{key} {i}", T), r*scale(T)*w, 10), info)
    TM = np.linspace(.190, .965, 42)
    for i, (nm, a0, a1, r0, r1) in enumerate(SECTORS):
        n = max(1, round((a1-a0)/11)); w = (a1-a0)/n
        for k in range(n):       # one mesh per fascicle bundle
            add(f"{nm}, bundle {k+1}", "limb muscle", ["muscle", "muscle light", "muscle dark"][(i+k) % 3], sector_mesh(a0+k*w+.5, a0+(k+1)*w-.5, r0, r1, TM), "limb_" + nm.split(",")[0].lower().replace(" ", "_"))
    for sg in (-1, 1):           # crossed helical straps: twist and hoop tension without a joint
        for k in range(9):
            t = np.linspace(.20, .97, 70); a = k*TAU/9 + sg*2.25*TAU*(t-.2)/.77; off = .2360 if sg > 0 else .2405; q = P.limb_point(t, a, off); up = q - P.limb_point(t, a, off-.02)
            add(f"Helical strap {'right' if sg > 0 else 'left'}-handed {k+1}", "limb muscle", "muscle light", sweep(q, .0020, 6, r2=.026*scale(t), up=up), "limb_helical")
    LS = np.linspace(.15, 1.0, 30)
    add("Limb fascia sleeve", "skin", "fascia", shell(*SKINS[1][1:], np.linspace(.17, .995, 26)), "limb_fascia")
    add("Limb fat", "skin", "fat", shell(*SKINS[2][1:], np.linspace(.18, .995, 26)), "blubber")
    add("Skin of the limb", "skin", "skin", shell(*SKINS[3][1:], LS, 36), "skin")
    # conduits
    TT = np.linspace(.0, .99, 70)
    def pipe(name, key, sysn, wm, lm, frac, info, t=TT):
        r = CONDUITS[key][2]*scale(t); p = line(key, t); add(name, sysn, wm, sweep(p, r, 10), info)
        if lm: add(name + " contents", sysn, lm, sweep(p, r*frac, 8), info)
    pipe("Limb artery", "artery", "arterial", "arterial wall", "oxygenated blood", .62, "limb_artery")
    pipe("Deep limb vein 1", "deep vein 1", "venous", "venous wall", "deoxygenated blood", .82, "limb_vein"); pipe("Deep limb vein 2", "deep vein 2", "venous", "venous wall", "deoxygenated blood", .82, "limb_vein")
    pipe("Limb nerve cord", "nerve cord", "nervous", "nerve", None, 1, "limb_cord"); pipe("Hydraulic line", "hydraulic line", "hydraulic", "hydraulic wall", "hydraulic fluid", .78, "hydraulic_line")
    pipe("Ink duct", "ink duct", "ink", "ink wall", "ink", .60, "ink_duct"); pipe("Lymph duct", "lymph duct", "immune", "lymph", None, 1, "lymph")
    for k in range(1, 16):       # vein valves every 20 cm stop the 6 m column from draining downwards
        t = k/16.; 
        for i in (1, 2):
            c = line(f"deep vein {i}", np.array([t]))[0]; d = P.limb_frame(np.array([t]))[0][0]; r = CONDUITS["deep vein 1"][2]*float(scale(t)); add(f"Vein valve {k}.{i}", "venous", "valve", sweep(np.array([c + d*.010, c, c - d*.010]), np.array([.80, .55, .12])*r, 8), "vein_valve")
    # segmental ganglia, motor and sensory branches, arterial side branches
    for k in range(NSEG):
        t = float((ts[k]+ts[k+1])/2); s = float(scale(t)); c = line("nerve cord", np.array([t]))[0]; add(f"Limb ganglion {k+1}", "nervous", "ganglion", ellipsoid(c, (.0285*s, .0285*s, .030*s), 6, 9), "ganglion")
        if t < .21:
            continue
        for sg, ang in (("dorsal", np.linspace(-62, 8, 12)), ("ventral", np.linspace(-126, -222, 12))):
            ang = np.r_[-90, ang]; rad = np.r_[.150, .1765, np.full(11, .2350)] if sg == "dorsal" else np.r_[.150, .1765, np.full(11, .2350)]
            q = P.limb_point(np.full(13, t + .004), np.deg2rad(ang), rad); add(f"Segment nerve {k+1} {sg}", "nervous", "nerve", sweep(smooth(q, 1), .0034*s, 5), "segment_nerve")
        if k % 2 == 0:
            for sg, ang in (("dorsal", np.linspace(62, -8, 12)), ("ventral", np.linspace(119, 212, 12))):
                ang = np.r_[90, ang]; q = P.limb_point(np.full(13, t - .010), np.deg2rad(ang), np.r_[.152, .1825, np.full(11, .2350)]); add(f"Segment artery {k+1} {sg}", "arterial", "arterial wall", sweep(smooth(q, 1), .0036*s, 5), "segment_artery")
                q = P.limb_point(np.full(13, t - .016), np.deg2rad(np.r_[107.5 if sg == "ventral" else 72.5, ang[1:]]), np.r_[.1515, .1825, np.full(11, .2350)]); add(f"Segment vein {k+1} {sg}", "venous", "venous wall", sweep(smooth(q, 1), .0042*s, 5), "segment_artery")
    for k in range(8):           # superficial skin veins: the radiator that sheds muscle heat
        t = np.linspace(.18, .97, 60); a = k*TAU/8 + .10*np.sin(t*42 + k); add(f"Skin vein {k+1}", "venous", "venous wall", sweep(P.limb_point(t, a, .2550), .0050*scale(t), 6), "skin_vein")
    foot(add)


def slab(r0, r1, z0, z1, a0, a1, n=7):
    a = np.linspace(a0, a1, n); q = lambda r, z: np.stack((r*np.cos(a), r*np.sin(a), np.full(n, z)), 1)
    ring = np.stack((q(r0, z0), q(r1, z0), q(r1, z1), q(r0, z1)), 1); v, f = loft(ring); return orient(v, f)


def foot(add):
    O = np.array([P.FOOT_R, 0, 0.]); put = lambda m: (m[0] + O, m[1]); H = foot43.H; w = .038; S = TAU/7
    for k in range(7):
        a0, a1 = k*S - S/2 + .001, k*S + S/2 - .001
        add(f"Heel cushion {k+1}", "skeleton", "fat", put(slab(.14, .30, .002, .0195, a0, a1, 9)), "cushion"); add(f"Heel cartilage {k+1}", "skeleton", "cartilage", put(slab(.14, .30, .0200, H, a0, a1, 9)), "cushion")
        # bone collar between the seven soft corridors that carry the digit vessels
        m = k*S + S/2; q = lambda r: np.pi/7 - np.arcsin(w/r)
        ring = []
        for r in np.linspace(.142, .298, 6):
            a = np.linspace(m - q(r), m + q(r), 7); ring.append(np.vstack((np.stack((r*np.cos(a), r*np.sin(a), np.full(7, H+.002)), 1), np.stack((r*np.cos(a[::-1]), r*np.sin(a[::-1]), np.full(7, .158)), 1))))
        v, f = loft(np.array(ring)); add(f"Load collar bone {k+1}", "skeleton", "bone", put(orient(v, f)), "collar")
        add(f"Ankle plate {k+1}", "skeleton", "bone", put(slab(.078, .298, .161, .189, m - .33, m + .33, 7)), "collar")
    add("Foot ink chamber", "ink", "ink wall", put(ellipsoid((0, 0, .105), (.058, .058, .032), 10, 18)), "foot_ink"); add("Foot ink", "ink", "ink", put(ellipsoid((0, 0, .105), (.050, .050, .024), 8, 16)), "foot_ink")
    add("Ink nozzle", "ink", "ink wall", put(sweep(np.array([[0, 0, .078], [0, 0, .026]]), .014, 10)), "foot_ink"); add("Ink nozzle valve", "ink", "valve", put(sweep(np.array([[0, 0, .031], [0, 0, .025]]), .0115, 10)), "foot_ink")
    q = np.vstack((line("ink duct", np.linspace(.97, .99, 3)), O + [0, .015, .19], O + [0, 0, .136])); add("Ink feed", "ink", "ink wall", sweep(smooth(q, 2), .006, 8), "foot_ink")
    # dorsal cuff of the foot
    a = np.arange(40)*TAU/40; prof = [(.150, .262), (.245, .258), (.320, .238), (.352, .205), (.360, .150), (.356, .070), (.335, .022)]
    v, f = loft(np.stack([np.stack((r*np.cos(a), r*np.sin(a), np.full(40, z)), 1) for r, z in prof]), caps=False); v2 = v.copy(); v2[:, :2] *= .965; v2[:, 2] -= .008; k = len(v); i = np.arange(40); j = (i+1) % 40; o = 6*40
    f = np.vstack((f, f[:, ::-1]+k, np.stack((i, j, k+j), 1), np.stack((i, k+j, k+i), 1), np.stack((o+i, k+o+j, o+j), 1), np.stack((o+i, k+o+i, k+o+j), 1))); add("Skin of the foot", "skin", "skin", put(orient(np.vstack((v, v2)), f)), "skin")
    ctl = [foot43.Control()]*7; tr, rec = tracks(); rec = np.array([r["point"] for r in rec])
    mats = {2: ("limb muscle", "muscle"), 20: ("limb muscle", "muscle light"), 19: ("limb muscle", "muscle dark"), 27: ("skeleton", "elastin"), 7: ("skeleton", "tendon"), 21: ("nervous", "nerve"), 13: ("nervous", "nerve")}
    for d in range(7):
        D = Digit(d, ctl[d]); v = D.surface(26, 24).reshape(26, 24, 3); m, f = loft(v); add(f"Skin of digit {d+1}", "skin", "skin", put(orient(m, f)), "digit_skin")
        groups = {}
        for x in tr:
            kind = x["name"].rstrip("0123456789. ")
            if kind == "opposed oblique" and int(x["name"].split(".")[-1]) % 2:
                continue
            step = 4 if len(x["p"]) > 40 else max(1, (len(x["p"])-1)//3)
            q = x["p"][::step]; q = np.vstack((q, x["p"][-1:])) if len(q) < 2 or not np.allclose(q[-1], x["p"][-1]) else q
            rad = {2: .0068, 20: .0028, 19: .0030, 27: .0022, 7: .0030, 21: .0018, 13: .0058}[x["mat"]]
            taper = 1 - .62*np.clip(q[:, 0]/foot43.L, 0, 1); groups.setdefault((kind, x["mat"]), []).append(sweep(D.forward(q), rad*taper, 5 if x["mat"] in (2, 13) else 3))
        for (kind, mat), ms in groups.items():
            s, c = mats[mat]; add(f"Digit {d+1} {kind}", s, c, put(merge(ms)), "digit_" + {2: "long", 20: "obl", 19: "trans", 27: "elastin", 7: "tendon", 21: "nerve", 13: "nerve"}[mat])
        add(f"Digit {d+1} touch organs", "sensory", "ganglion", put(merge([ellipsoid(q, (.0042,)*3, 4, 6) for q in D.forward(rec)])), "touch")
    for x, (nm, sysn, mat) in zip(routes(0, ctl), (("Foot arterial", "arterial", "arterial wall"), ("Foot venous", "venous", "venous wall"))):
        add(nm + " ring", sysn, mat, put(sweep(np.vstack([q[:-1:4] for q in x["ring"]] + [x["ring"][0][:1]]), x["ring_r"], 8)), "foot_vessel")
        key = "artery" if sysn == "arterial" else "deep vein 1"; e = line(key, np.array([.99]))[0]; r0 = x["ring"][0][0] + O
        z = np.array([e, e + unit(e - line(key, np.array([.95]))[0])*.02, r0 + [0, 0, .02], r0]); add(nm + " feed", sysn, mat, sweep(smooth(z, 2), x["ring_r"], 8), "foot_vessel")
        for d in range(7):
            add(f"{nm} branch {d+1}", sysn, mat, put(sweep(x["branches"][d][::3], x["branch_r"], 7)), "foot_vessel"); q = x["axial"][d][::4]; add(f"{nm} digit line {d+1}", sysn, mat, put(sweep(q, .0050*(1-.62*np.linspace(0, 1, len(q))), 6)), "foot_vessel")


def section_audit():
    """Exact clearance of all limb cross-section parts at hip scale (negative = overlap)."""
    c = {k: (r*np.array([np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))]), q) for k, (a, r, q) in CONDUITS.items()}; k = list(c); m = 1.
    worst = None
    def low(v, n):
        nonlocal m, worst
        if v < m: m, worst = v, n
    for i, a in enumerate(k):
        low(np.linalg.norm(c[a][0]) - c[a][1] - BONE*1.035 - .0035, (a, "bone"))
        for b in k[:i]: low(np.linalg.norm(c[a][0]-c[b][0]) - c[a][1] - c[b][1], (a, b))
        for nm, a0, a1, r0, r1 in SECTORS:
            t = np.linspace(np.deg2rad(a0), np.deg2rad(a1), 40); rr = np.linspace(r0, r1, 40); q = np.vstack([np.stack((r*np.cos(t), r*np.sin(t)), 1) for r in (r0, r1)] + [np.stack((rr*np.cos(x), rr*np.sin(x)), 1) for x in (t[0], t[-1])])
            d = np.linalg.norm(q - c[a][0], axis=1).min(); ang = np.degrees(np.arctan2(c[a][0][1], c[a][0][0])); ins = any(a0 <= ang + z <= a1 for z in (-360, 0, 360)) and r0 <= CONDUITS[a][1] <= r1
            low(-1. if ins else d - c[a][1], (a, nm))
    return float(m), worst
