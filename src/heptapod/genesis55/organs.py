"""Trunk contents: fixed structures, demand-sized organs and the exclusive packing solver."""
import numpy as np
from heptapod.genesis55 import plan as P
from heptapod.genesis55.core import (TAU, ell_field, line_field, TubeMap, smin, grid, surface_nets, smooth,
                                      resample, unit, length, rotz, largest)

MID = P.ANG + np.pi / 7        # directions between neighbouring columns
GAP = .008                     # serous film kept between neighbouring organs
Z_COL = np.linspace(3.36, 8.62, 21)


def polar(a, r, z):
    return np.array([r * np.cos(a), r * np.sin(a), z])


def column_axis(j, z):
    return P.on_wall(wall_angle(P.ANG[j], z), z, P.WALL * P.wall_scale(z) + .004)


def wall_angle(a, z):
    """Ellipse parameter whose geometric direction is a."""
    return np.arctan2(np.sin(a) * P.rx(z), np.cos(a) * P.ry(z))


def inner(a, z, depth):
    return P.on_wall(wall_angle(a, z), z, depth)


def spindle(pts, w, system):
    """Belly-shaped path: per-point radii follow the control widths."""
    p = np.asarray(pts, float); q = smooth(p, 3); s = np.linalg.norm(np.diff(p, axis=0), axis=1); s = np.r_[0, np.cumsum(s)] / s.sum()
    u = np.linalg.norm(np.diff(q, axis=0), axis=1); u = np.r_[0, np.cumsum(u)] / u.sum()
    return q, np.interp(u, s, w), system


def fixed(b):
    """Structures whose position is set by load paths or by continuity. name -> (path, radius, system)."""
    R = {}
    for j in range(7):
        z = np.linspace(3.20, 8.66, 40)
        c = column_axis(j, z); R[f"column{j}"] = (c, .064, "skeleton")
        # paired axial retractors flank every column; they also swing the limb below
        zz = np.linspace(3.72, 8.35, 34); u = (zz - zz[0]) / (zz[-1] - zz[0])
        w = np.sin(np.pi * np.clip(u*.94 + .05, 0, 1))**.55
        for s in (-1, 1):
            e = inner(P.ANG[j], zz, P.WALL*P.wall_scale(zz) + .064)
            t = np.array([-np.sin(P.ANG[j]), np.cos(P.ANG[j]), 0])
            R[f"retractor{j}.{s}"] = (e + s * (.084 + .068*w)[:, None] * t, .018 + .052*w, "muscle")
        # hip socket and girdle strut
        h = polar(P.ANG[j], P.HIP_R, P.HIP_Z); o = polar(P.ANG[j], P.HIP_R - .06, P.HIP_Z + .03)
        R[f"socket{j}"] = (np.array([h, o]), .185, "skeleton")
        k = (j + 1) % 7; a = np.linspace(P.ANG[j], P.ANG[j] + TAU/7, 9)
        R[f"girdle{j}"] = (np.stack([polar(x, P.HIP_R - .13, P.HIP_Z + .06) for x in a]), .072, "skeleton")
        R[f"ilium{j}"] = (smooth(np.array([o + [0, 0, .10], polar(P.ANG[j], .80, 3.10), column_axis(j, 3.36)])), .060, "skeleton")
        # meridional nerve cord, artery and vein share the sheltered channel between the two retractors
        zz = np.linspace(3.40, 8.62, 44); t = np.array([-np.sin(P.ANG[j]), np.cos(P.ANG[j]), 0])
        dd = P.WALL*P.wall_scale(zz)
        R[f"radial nerve{j}"] = (inner(P.ANG[j], zz, dd + .094), .016, "nervous")
        R[f"radial artery{j}"] = ((inner(P.ANG[j], zz, dd + .133) - .0195*t)[:-3], .0155, "arterial")
        R[f"radial vein{j}"] = ((inner(P.ANG[j], zz, dd + .133) + .0195*t)[:-3], .0175, "venous")
        # hip levators, depressors and rotators
        d, n, bb = P.limb_frame(np.array([.05, .10, .16])); c = P.limb_center(np.array([.05, .10, .16])); M = rotz(P.ANG[j])
        for k, (off, a1) in enumerate(((-.352, -46), (-.165, -16), (.165, 16), (.352, 46))):
            q = P.ANG[j] + off            # four-headed levator fan, two heads on each side of the column
            hi = [P.on_wall(wall_angle(q, z), z, dp) for z, dp in ((3.93, .150), (3.66, .126), (3.36, .130))]
            end = [M @ P.limb_point(.105, np.deg2rad(a1), .205), M @ P.limb_point(.185, np.deg2rad(a1*.93), .176)]
            R[f"hip levator{j}.{k}"] = spindle(hi + end, np.array([.022, .080, .0925, .060, .018]), "muscle")
        for s in (-1, 1):
            lo = [polar(P.ANG[j] + s*.30, .44, 2.74), polar(P.ANG[j] + s*.12, .60, 2.60)]
            end = [M @ (c[0] - .215*n[0] + s*.062*bb[0]), M @ (c[1] - .200*n[1] + s*.062*bb[1]), M @ (c[2] - .185*n[2] + s*.055*bb[2])]
            R[f"hip depressor{j}.{s}"] = spindle(lo + end, np.array([.018, .052, .054, .044, .014]), "muscle")
            g = polar(P.ANG[j] + s*.40, P.HIP_R + .045, P.HIP_Z + .02)
            end = [M @ (c[0] + s*.225*bb[0]), M @ (c[2] + s*.200*bb[2])]
            R[f"hip rotator{j}.{s}"] = spindle([g] + end, np.array([.020, .040, .014]), "muscle")
    r = b["r"]
    R["esophagus"] = (smooth(np.array([[0, 0, 2.86], [0, -.03, 3.15], [-.10, -.24, 3.55], [-.14, -.30, 4.1], [-.13, -.29, 4.7], [-.08, -.16, 4.98]]), 3), .052, "digestive")
    # colon: a two-storey horseshoe around the pelvis, open at the back for the great vessels
    th = np.deg2rad(np.linspace(50, -230, 60)); hs = lambda a, z: np.stack((.50*np.cos(a), .465*np.sin(a), np.full(len(a), z)), 1)
    R["colon"] = (np.vstack((hs(th, 3.735), hs(th[::-1], 3.535))), b["r_col_out"], "digestive")
    R["rectum"] = (smooth(np.array([R["colon"][0][-1], [.31, .47, 3.50], [.19, .56, 3.57], [.03, .575, 3.84], [0, .66, 4.03], [0, .800, 4.08]]), 3), .058, "digestive")
    R["aorta"] = (smooth(np.array([[-.10, .02, 7.16], [-.10, .12, 7.34], [-.10, .33, 7.32], [-.095, .40, 6.9], [-.09, .39, 6.0], [-.09, .35, 5.2], [-.09, .34, 4.4], [-.09, .355, 3.8], [-.09, .355, 3.36], [-.09, .35, 3.12], [-.09, .39, 3.01], [-.09, .47, 2.99]]), 3), None, "arterial")
    q = R["aorta"][0]; R["aorta"] = (q, np.interp(q[:, 2], [3., 4.8, 5.4, 6.4], [r["ring_a"], r["ring_a"], .92*r["aorta"], r["aorta"]]), "arterial")
    R["cava.lower"] = (smooth(np.array([[.09, .47, 3.11], [.10, .40, 3.34], [.10, .36, 3.8], [.09, .34, 4.4], [.09, .35, 5.2], [.09, .39, 6.0], [.10, .37, 6.5], [.17, .20, 6.72]]), 3), None, "venous")
    q = R["cava.lower"][0]; R["cava.lower"] = (q, np.interp(q[:, 2], [3.1, 4.8, 5.6, 6.4], [r["ring_v"], r["ring_v"], .92*r["cava"], r["cava"]]), "venous")
    R["cava.upper"] = (smooth(np.array([[.12, .13, 8.62], [.16, .30, 8.3], [.17, .36, 7.8], [.19, .30, 7.3], [.18, .16, 7.12]]), 3), r["cava_up"], "venous")
    R["carotid"] = (smooth(np.array([[-.10, .33, 7.32], [-.13, .37, 7.7], [-.14, .31, 8.3], [-.11, .13, 8.62]]), 3), r["carotid"], "arterial")
    # limb roots: vessels leave beside the hip socket on one flank, nerve and water line on the other
    from heptapod.genesis55.limb import line, CONDUITS
    d0, n0, b0 = (x[0] for x in P.limb_frame(np.array([0.]))); hip = P.limb_center(0.)
    side = lambda ang, rad, ax: hip + ax*d0 + rad*(np.cos(np.deg2rad(ang))*n0 + np.sin(np.deg2rad(ang))*b0)
    t3 = np.array([.035])
    for j in range(7):
        M = rotz(P.ANG[j]); A = P.ANG[j]; L = lambda *q: [M @ x for x in q]
        def put(name, pts, rad, system, taper=1.):
            q = smooth(np.array(pts), 3); R[f"{name}{j}"] = (q, rad*np.linspace(1, taper, len(q)), system)
        put("limb artery root", L(line("artery", t3)[0], side(64, .206, .0), side(63, .217, -.07)) + [polar(A + .215, .73, 3.075), polar(A + .185, .60, 3.055), polar(A + .16, .48, 2.99)], CONDUITS["artery"][2], "arterial")
        v = (line("deep vein 1", t3)[0] + line("deep vein 2", t3)[0]) / 2
        put("limb vein root", L(line("deep vein 1", t3)[0], side(37, .206, .0), side(33, .217, -.07)) + [polar(A + .135, .74, 3.155), polar(A + .10, .635, 3.20)], .0150, "venous", 1.3)
        put("limb nerve root", L(line("nerve cord", t3)[0], side(-60, .206, .0), side(-58, .217, -.07)) + [polar(A - .21, .775, 3.13), polar(A - .17, .78, 3.28), R[f"radial nerve{j}"][0][0]], CONDUITS["nerve cord"][2], "nervous", .75)
        put("nerve ring link", [polar(A - .20, .745, 3.09), polar(A - .19, .60, 3.03), polar(A - .17, .50, 2.885), polar(A - .16, .37, 2.88)], .010, "nervous")
        put("hydraulic root", L(line("hydraulic line", t3)[0], side(-86, .206, .0), side(-82, .216, -.075)) + [polar(A - .285, .735, 3.06), polar(A - .36, .69, 3.17)], .0125, "hydraulic")
    a = np.linspace(0, TAU, 57)
    R["nerve ring"] = (np.stack((.37*np.cos(a), .37*np.sin(a), np.full(57, 2.88)), 1), .0145, "nervous")
    R["arterial ring"] = (np.stack((.48*np.cos(a), .48*np.sin(a), np.full(57, 2.99)), 1), r["ring_a"], "arterial")
    R["venous ring"] = (np.stack((.48*np.cos(a), .48*np.sin(a), np.full(57, 3.11)), 1), r["ring_v"], "venous")
    R["trachea"] = (np.array([[0, -.02, 7.62], [0, -.02, 8.30]]), .062, "vocal")
    R["capsule"] = None
    return R


CAPSULE = (np.array([0, 0, 8.98]), np.array([.262, .228, .300]))   # inner braincase
CAP_T = .016


def capsule_field(p):
    return ell_field(p, CAPSULE[0], CAPSULE[1] + CAP_T)


def organ(name, system, material, vol, blobs, wall=0., lumen=None, k=.03, lining=None):
    return dict(name=name, system=system, material=material, volume=float(vol), blobs=blobs, wall=wall, lumen=lumen, k=k, lining=lining)


def specs(b):
    """Every grown organ: target volume in m3 and seed shape (centre, relative semi-axes)."""
    L = 1e-3; O = []
    add = lambda *a, **k: O.append(organ(*a, **k))
    # mouth and gut
    add("buccal mass", "digestive", "muscle", .046, [((0, 0, 2.68), (.24, .24, .20))])
    for s in (-1, 1):
        add(f"salivary gland {'LR'[s > 0]}", "digestive", "gland", .0035, [((s*.21, .10, 3.02), (.07, .06, .10))])
    add("crop", "digestive", "digestive wall", b["crop_L"]*L*1.18, [((-.12, -.18, 5.12), (.20, .17, .22))], wall=.010, lumen="digestive contents")
    add("stomach", "digestive", "digestive wall", b["stomach_L"]*L*1.42, [((.16, -.15, 5.30), (.24, .20, .30)), ((.22, -.05, 4.98), (.13, .13, .16))], wall=.024, lumen="digestive contents", k=.08)
    add("intestine", "digestive", "mucosa", b["intestine_region"], [((0, -.02, 4.42), (.44, .36, .54))])
    lv = b["liver_kg"] / 1060
    add("liver R", "digestive", "liver", lv*.58, [((.40, -.02, 5.72), (.24, .30, .26)), ((.18, -.28, 5.84), (.22, .17, .18))], k=.09)
    add("liver L", "digestive", "liver", lv*.42, [((-.40, -.02, 5.68), (.22, .30, .25)), ((-.20, -.28, 5.80), (.18, .16, .17))], k=.09)
    add("gall bladder", "digestive", "digestive wall", .0045, [((.10, -.36, 5.50), (.06, .05, .09))], wall=.004, lumen="bile")
    add("pancreas", "digestive", "gland", .013, [((.02, .16, 4.98), (.17, .06, .06)), ((-.14, .15, 5.04), (.09, .06, .06))], k=.05)
    # excretion
    for s in (-1, 1):
        add(f"kidney {'LR'[s > 0]}", "excretory", "excretory", b["kidney_kg"]/2/1050, [((s*.31, .29, 4.76), (.08, .075, .16))])
        add(f"adrenal gland {'LR'[s > 0]}", "endocrine", "gland", .0006, [((s*.30, .31, 5.02), (.05, .035, .03))])
        add(f"gonad {'LR'[s > 0]}", "reproductive", "reproductive", .015, [((s*.42, .06, 3.42), (.09, .10, .13))])
    add("bladder", "excretory", "excretory", b["bladder_L"]*L*1.22, [((.0, .20, 3.36), (.19, .13, .13))], wall=.007, lumen="urine")
    # ink
    add("ink gland", "ink", "gland", .012, [((.24, -.30, 3.36), (.11, .09, .10))])
    add("ink sac", "ink", "ink wall", .0145, [((-.24, -.36, 3.36), (.11, .09, .12))], wall=.006, lumen="ink")
    # water-vascular bladders that inflate the digits, and one booster heart per limb vein
    for j in range(7):
        c = polar(MID[j], .69, 3.30)
        add(f"hydraulic bladder {j+1}", "hydraulic", "hydraulic wall", .024, [(c, (.15, .15, .15))], wall=.010, lumen="hydraulic fluid")
        c = polar(P.ANG[j] + .085, .60, 3.245)
        add(f"limb heart {j+1}", "heart", "cardiac muscle", .0030, [(c, (.075, .075, .075))], wall=.016, lumen="deoxygenated blood")
    # blood and defence
    add("spleen", "immune", "immune", b["spleen_kg"]/1060*.8, [((-.42, .20, 5.24), (.11, .12, .20))])
    add("thymus", "immune", "immune", .009, [((0, -.30, 7.44), (.16, .06, .10))])
    H = np.array([.0, .0, 6.92])
    add("left ventricle", "heart", "cardiac muscle", b["lv_outer"], [(H + [-.10, -.10, -.02], (.21, .20, .27))], wall=.08, lumen="oxygenated blood")
    add("right ventricle", "heart", "cardiac muscle", b["rv_outer"], [(H + [.17, -.14, .0], (.15, .18, .23))], wall=.02, lumen="deoxygenated blood")
    add("left atrium", "heart", "cardiac muscle", b["at_outer"], [(H + [-.10, .12, .22], (.15, .11, .13))], wall=.010, lumen="oxygenated blood")
    add("right atrium", "heart", "cardiac muscle", b["at_outer"], [(H + [.17, .10, .08], (.12, .11, .15))], wall=.010, lumen="deoxygenated blood")
    # breathing: seven units between the columns, in line: intake sac -> lung -> exhaust sac
    for j in range(7):
        a = MID[j]
        q = lambda z, f: inner(a, z, P.WALL*P.wall_scale(z)) * np.array([f, f, 1])
        add(f"intake sac {j+1}", "respiratory", "elastic membrane", b["sac_in"], [(q(6.02, .74), (.24, .22, .30)), (q(5.45, .80), (.17, .15, .30))], wall=.004, lumen="gas", k=.10)
        add(f"lung {j+1}", "respiratory", "exchange tissue", b["lung_L"]*L/7, [(q(6.74, .73), (.17, .17, .26))])
        add(f"exhaust sac {j+1}", "respiratory", "elastic membrane", b["sac_out"], [(q(7.62, .68), (.24, .22, .32)), (q(8.12, .66), (.16, .15, .20))], wall=.004, lumen="gas", k=.10)
    # voice
    add("voice chest", "vocal", "elastic membrane", .024, [((0, -.02, 7.56), (.14, .13, .12))], wall=.008, lumen="gas")
    for s in (-1, 1):
        add(f"resonator {'LR'[s > 0]}", "vocal", "elastic membrane", .021 if s < 0 else .013, [((s*.20, -.04, 8.10), (.10, .10, .17))], wall=.008, lumen="gas")
    add("thyroid gland", "endocrine", "gland", .0022, [((0, .15, 7.98), (.08, .035, .06))])
    # stores and cushions
    f = b["fat_body"]
    add("mesenteric fat body", "store", "fat", f*.32, [((0, .24, 4.4), (.3, .1, .4))])
    add("pelvic fat pad", "store", "fat", f*.12, [((0, -.30, 3.62), (.3, .12, .10))])
    add("heart fat pad", "store", "fat", f*.05, [((0, -.30, 6.58), (.14, .10, .12))])
    add("crown cushion", "store", "fat", f*.20, [((0, 0, 9.44), (.30, .25, .22))])
    add("brain base cushion", "store", "fat", f*.16, [((0, 0, 8.66), (.48, .40, .10))])
    for j in range(7):
        add(f"pelvic floor muscle {j+1}", "deep muscle", "muscle", .052, [(polar(MID[j], .56, 2.76), (.15, .15, .14))])
    return O


def raw_field(o, p):
    """Growth field of one organ (distance-like, unweighted)."""
    f = None
    for c, r in o["blobs"]:
        r = np.asarray(r, float); g = ell_field(p, c, r)
        f = g if f is None else smin(f, g, o["k"])
    return f if "steep" not in o else f*o["steep"]         # a steep field holds a small gland together between big neighbours


DOMAIN = ((-1.32, -1.32, 2.2), (1.32, 1.32, 9.9))


def fixed_field(R, p):
    """Distance to every fixed structure; the map is built once per layout."""
    if "_map" not in R:
        R["_map"] = None
        MAPS[id(R)] = TubeMap([(v[0], v[1]) for v in R.values() if isinstance(v, tuple)], *DOMAIN)
    return np.minimum(MAPS[id(R)](p), capsule_field(p))


MAPS = {}


def coelom_field(p):
    f = P.trunk_field(p); z = np.clip(p[..., 2], P.Z0, P.Z1)
    return f + P.WALL * P.wall_scale(z)


def smax(a, b, k):
    return -smin(-a, -b, k)


class Packing:
    """Weighted distance partition. Organs meet at equal weighted distance, so none can overlap."""
    def __init__(self, organs, R, h=.035):
        self.O = organs; self.R = R; self.h = h
        p, self.lo, self.n = grid([-1.2, -1.0, 2.36], [1.2, 1.0, 9.92], h)
        c = coelom_field(p); self.mask = c < -GAP/2; self.p = p[self.mask]
        self.avail = np.maximum(c[self.mask], GAP - fixed_field(R, self.p))
        self.p = self.p[self.avail < 0]; self.space = len(self.p) * h**3
        self.F = np.stack([raw_field(o, self.p) for o in organs]).astype(np.float32)
        self.w = np.zeros(len(organs)); self.mult = np.ones(len(organs))

    def assign(self):
        g = self.F - self.w[:, None].astype(np.float32)
        i = np.argmin(g, 0); q = np.arange(g.shape[1]); m = g[i, q].copy(); g[i, q] = 9; s = g.min(0)
        own = (m < 0) & (m < s - GAP)
        return np.bincount(i[own], minlength=len(self.O)) * self.h**3

    def solve(self, rounds=220):
        T = np.array([o["volume"] for o in self.O]); T = T * (1 + 4.84 * T**(-1/3) * .0033) * self.mult; step = .5   # allow for rounding and vessel grooves
        for it in range(rounds):
            v = self.assign(); e = T - v
            self.w += np.clip(step * e / (4.84 * np.maximum(v, T*.3)**(2/3)), -.02, .02)
            if it > 60:
                step = .3
        self.got = self.assign(); return self.got

    def refit(self, extra, rounds=140):
        """Re-inflate every organ after vessels have taken their share of the space."""
        k = extra(self.p) > GAP; self.p = self.p[k]; self.F = self.F[:, k]; return self.solve(rounds)

    def field(self, i, p, extra=None):
        """Smooth final field of organ i (<0 inside), with neighbours, wall and fixed parts removed."""
        g = raw_field(self.O[i], p) - self.w[i]
        lo = p.reshape(-1, 3).min(0); hi = p.reshape(-1, 3).max(0); other = np.full(g.shape, 1e3)
        for j, o in enumerate(self.O):
            if j == i:
                continue
            r = max(np.max(r) for _, r in o["blobs"]) + max(self.w[j], 0) + .3
            c = np.array([c for c, _ in o["blobs"]], float)
            if np.any(c.max(0) + r < lo) or np.any(c.min(0) - r > hi):
                continue
            other = np.minimum(other, raw_field(o, p) - self.w[j])
        f = smax(g, (g - other + GAP) / 2, .012)
        f = smax(f, coelom_field(p) + GAP/2, .012)
        d = fixed_field(self.R, p)
        if extra is not None:
            d = np.minimum(d, extra(p))
        return smax(f, GAP - d, .012)

    def tune(self, extra):
        """Measure each organ on its own fine grid and correct the target for what rounding removed."""
        for i, o in enumerate(self.O):
            lo, hi = self.bbox(i); h = max(.009, float(np.prod(hi - lo))**(1/3) / 24); p, _, _ = grid(lo - h, hi + h, h); f = self.field(i, p, extra)
            v = float((largest(f) < 0).sum()) * h**3; self.mult[i] *= np.clip(o["volume"] / max(v, 1e-6), .70, 1.5)
        return self.solve(110)

    def voxels(self, cut):
        g = self.F - self.w[:, None].astype(np.float32); own = g.argmin(0)
        return {o["name"]: self.p[(own == i) & (g[i] < cut)] for i, o in enumerate(self.O)}

    def bbox(self, i):
        g = self.F - self.w[:, None].astype(np.float32); m = (g[i] < .02)
        q = self.p[m]
        return q.min(0) - .06, q.max(0) + .06


def fill_tube(field, lo, hi, r_out, pitch, wave=.016, wavelength=.42):
    """Pack one continuous tube into a region as stacked hairpin loops, top to bottom.

    Neighbouring runs share the same gentle wave, so their spacing stays constant. Each pair of
    joined runs is cut to a common end, which keeps every hairpin inside the region.
    """
    xs = np.arange(lo[0], hi[0], .02); ys = np.arange(lo[1] + r_out, hi[1] - r_out + 1e-9, pitch); kx = TAU / wavelength
    def bend(x, y, z, f):
        x = np.asarray(x, float)
        return np.stack((x, y + wave*np.sin(kx*x + f), z + .5*wave*np.sin(kx*x*.7 + 1.3)), -1)
    runs = []
    for m, z in enumerate(np.arange(hi[2] - r_out - wave, lo[2] + r_out + wave, -pitch)):
        layer = []; phase = .9 * m * 0
        for y in ys:
            ok = field(bend(xs, y, z, phase).astype(np.float32)) < -r_out - .003
            e = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
            if not len(e):
                continue
            a, b = max(zip(e[::2], e[1::2]), key=lambda q: q[1] - q[0])
            if (b - a) * .02 > 4.2 * r_out:
                layer.append([y, z, xs[a], xs[b-1]])
        # keep the longest block of adjacent rows
        blocks, cur = [], []
        for row in layer:
            if cur and row[0] - cur[-1][0] > pitch * 1.5:
                blocks.append(cur); cur = []
            cur.append(row)
        blocks.append(cur); layer = max(blocks, key=lambda q: sum(r[3] - r[2] for r in q)) if any(blocks) else []
        if layer:
            runs.append(layer)
    rows = []; back = False
    for layer in runs:
        if rows and abs(layer[-1][0] - rows[-1][0]) < abs(layer[0][0] - rows[-1][0]):
            layer = layer[::-1]
        elif rows is None:
            pass
        # start directly below the previous row when it exists in this layer
        rows += [list(r) for r in layer]
    side = 1
    ends = [[r[2], r[3]] for r in rows]
    for k in range(len(rows) - 1):           # row k and k+1 meet at x-high when k is even
        if k % 2 == 0:
            e = min(ends[k][1], ends[k+1][1]); ends[k][1] = ends[k+1][1] = e
        else:
            e = max(ends[k][0], ends[k+1][0]); ends[k][0] = ends[k+1][0] = e
    pts = []
    for k, (r, e) in enumerate(zip(rows, ends)):
        n = max(3, int((e[1] - e[0]) / .03)); x = np.linspace(e[0], e[1], n)
        if k % 2:
            x = x[::-1]
        pts.append(bend(x, r[0], r[1], 0.))
    return np.vstack(pts)
