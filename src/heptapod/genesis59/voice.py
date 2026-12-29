"""The voice organ of V57 and V58, fitted into the body: folds, slime pool, flute, wet lips and the hammer drums."""
import numpy as np
from heptapod.genesis55.core import TAU, sweep, ellipsoid, resample, smooth, unit, grid, surface_nets, length
from heptapod.genesis56.valves import shell
from heptapod.genesis59.variant import HAMMER_Y as Y, HAMMER_Z as ZH, POST, outlet
from heptapod.voice57.geometry import fold
from heptapod.voice57.organ import BASE as S, LISTS, NOZZLES

NAMES = ("Deep", "Middle", "High")
FOLDS = (("lower", 7.86, S["d1a"] + S["d1b"], S["dep1"], S["L1"]), ("upper", 8.05, S["d2a"] + S["d2b"], S["dep2"], S["L2"]))


def folds(m):
    """The folds get the shape that the sound simulation uses. Runs before their nerves and vessels grow."""
    for nm, z, thick, depth, L in FOLDS:
        for s in (-1, 1):
            v, f = fold(z, s, thick, depth, L)
            for p in m["parts"]:
                if p["name"] == f"Vocal fold {nm} {'left' if s < 0 else 'right'}": p.update(v=np.asarray(v, np.float32), f=np.asarray(f, np.int32), material="fold")


class Sac:
    """Shape queries on one packed echo sac."""
    def __init__(self, B, side):
        self.B, self.s = B, side; self.name = "resonator L" if side < 0 else "resonator R"; self.i = B.names.index(self.name); self.w = B.m["rep"][self.name]["wall_m"]; self.pts = B.cloud(self.name, 6000, hi=-self.w)

    def f(self, q): return self.B.K.field(self.i, np.atleast_2d(np.asarray(q, np.float32))[:, None], self.B.m["extra"])[:, 0]

    def march(self, a, b, depth, n=240):
        """First point on the way from a to b that lies this deep in the sac."""
        q = np.asarray(a, float) + np.linspace(0, 1, n)[:, None]*(np.asarray(b, float) - a); k = np.flatnonzero(self.f(q) < -depth); return q[k[0]] if len(k) else None


def hammers(B, sacs):
    add = B.P.add; g = S["h_gap"]; a = np.linspace(0, TAU, 33); rep = []
    for k, nm in enumerate(NAMES):
        R, z, mass = LISTS["pl_r"][k], ZH[k], LISTS["h_m"][k]; rh = (3*mass/1100/(4*np.pi*1.21))**(1/3); base = np.array([0, Y + R + .012, z]); clouds = []
        add(f"{nm} hammer head", "vocal", "cartilage", ellipsoid((0, Y, z), (rh, rh*1.1, rh*1.1), 11, 16), "hammer_head"); add(f"{nm} hammer stem", "vocal", "tendon", sweep(np.linspace([0, Y + rh, z], base, 9), np.linspace(.0048, .0040, 9), 8), "hammer_stem")
        for s in (-1, 1):
            sd = "left" if s < 0 else "right"; xp = s*(g + rh); t = max(.0022, LISTS["pl_mu"][k]/1250); sac = sacs[s]
            add(f"{nm} drum plate {sd}", "vocal", "plate", sweep(np.array([[xp, Y, z], [xp + s*t, Y, z]]), R, 36), "hammer_plate"); rim = np.stack((np.full(33, xp + s*t/2), Y + (R + .004)*np.cos(a), z + (R + .004)*np.sin(a)), 1); add(f"{nm} plate rim {sd}", "vocal", "cartilage", sweep(rim, .0042, 8), "plate_rim")
            add(f"{nm} plate rim {sd} foot", "vocal", "cartilage", sweep(np.array([[xp + s*t/2, Y + R + .004, z], [xp*.55, Y + R + .011, z], base]), .0040, 7), "hammer_frame")
            mus = np.array([[s*.004, Y + max(rh*1.5, R*.45), z], [xp*.45, Y + R*.80, z - .003], [xp*.80, Y + R + .006, z - .009]]); q = resample(smooth(mus, 2), 9); add(f"{nm} hammer muscle {sd}", "vocal", "muscle", sweep(q, .0022 + .0050*np.sin(np.linspace(.25, np.pi - .25, 9))*(R/.085)**.5, 9), "hammer_muscle"); clouds.append(q)
            # funnel: leaves the plate straight, then turns to the nearest reachable part of the sac
            out = np.array([xp + s*(t + .0015), Y, z]); d = np.linalg.norm((sac.pts - [s*.17, Y - .02, z])*[.6, 1, 1.25], axis=1); aim = sac.pts[np.argsort(d)[:60]].mean(0); hit = sac.march(out, aim, .001); hit = aim if hit is None else hit; end = hit + unit(aim - out)*.006
            path = resample(smooth(np.array([out, [s*(abs(xp) + .030), Y - .002, z], out*.35 + end*.65 + [0, .006, 0], end]), 3), 15); r1 = R*.40; prof = r1 + (R + .001 - r1)*(1 - np.linspace(0, 1, 15))**1.5; add(f"{nm} drum funnel {sd}", "vocal", "airway wall", shell(path, prof, .0024, 24), "drum_funnel")
            rep.append(dict(drum=f"{nm} {sd}", plate_mm=2e3*R, gap_mm=1e3*g, hammer_g=1e3*mass, funnel_mm=round(1e3*length(path)), funnel_end_depth_mm=round(-1e3*float(sac.f(end)[0]), 1)))
        c = np.vstack(clouds); jit = np.random.default_rng(k).normal(0, .0028, (240, 3)); c = np.repeat(c, 14, 0)[:240] + jit[:len(np.repeat(c, 14, 0)[:240])]; low = nm.lower(); edge = np.vstack([np.stack((np.full(60, s*(g + rh + .001)), Y + (R + .004)*np.cos(u), z + (R + .004)*np.sin(u)), 1) for s in (-1, 1) for u in [np.linspace(0, TAU, 60, endpoint=False)]])
        for kind, sysn, mat, info, r in (("artery", "arterial", "arterial wall", "fine_artery", .0024), ("vein", "venous", "venous wall", "fine_vein", .0028), ("nerve", "nervous", "nerve", "organ_nerve", .0020)):
            root, r, _ = B.tap(sysn, c, r); stem = [root*.45 + (base + [0, .012, 0])*.55 + [0, .01, 0], base + [0, .009, .004*(k+1)]]; B.branch(f"{nm} hammer · {kind} branches", sysn, mat, info, np.vstack((c, edge)), root, r, 7, False, stem, rmin=1.2e-4)
    c = resample(smooth(POST, 2), 60); i, j = 14, 50; add("Hammer post", "vocal", "cartilage", sweep(c[i:j], np.interp(np.arange(i, j), [i, i+6, j-6, j], [.0075, .0085, .0065, .0055]), 10), "hammer_frame")
    for nm, p, e in (("lower", c[i], c[0]), ("upper", c[j-1], c[-1])):        # two arms each way, so that the post stands on the windpipe
        for s in (-1, 1): add(f"Hammer post {nm} arm {'left' if s < 0 else 'right'}", "vocal", "cartilage", sweep(resample(smooth(np.array([p, p*.5 + e*.5 + [s*.022, 0, 0], [s*.036, .028, e[2]]]), 2), 12), np.linspace(.0052, .0036, 12), 7), "hammer_frame")
    return rep


def pool(B, sac):
    """Slime pool, manifold, six nozzles and rising bubbles in the left sac."""
    add = B.P.add; pts = sac.pts; zf = float(pts[:, 2].min()); zs = zf + S["trap_h"]; lo, hi = pts.min(0) - .02, pts.max(0) + .02; hi[2] = zs + .03; p, l, _ = grid(lo, hi, .0065); F = B.K.field(sac.i, p, B.m["extra"]) + sac.w + .001; f = np.maximum(F, p[..., 2] - zs); vol = float(np.clip(.5 - f/.0065, 0, 1).sum())*.0065**3
    e, r, _ = B.edges[("Bubble pipe", "voice chest")]; port = e[np.argmax(e[:, 2])]
    c = pts[pts[:, 2] < zf + .05].mean(0); floor = []                      # manifold follows the floor of the sac from the pipe towards its deepest region
    for t in np.linspace(0, 1, 7):
        q = port*(1-t) + np.array([min(port[0] - .10, c[0] - .05), port[1], port[2]])*t; h = sac.march([q[0], q[1], q[2] - .10], [q[0], q[1], q[2] + .14], sac.w + .006); floor.append(h if h is not None else floor[-1] + [-.004, 0, 0] if floor else port)
    floor = smooth(np.array(floor), 1); man = resample(np.vstack((port, floor)), 20); add("Bubble manifold", "vocal", "airway wall", sweep(man, .0062, 10), "bubble_pipe"); rng = np.random.default_rng(4); at = resample(floor, 6)
    cut = float(at[:, 1].min()) - .002; add("Slime pool", "vocal", "slime", surface_nets(np.maximum(f, cut - p[..., 1]), l, .0065, relax=1), "bubble_pool")       # drawn cut open, so that the bubbles show
    for k, r0 in enumerate(NOZZLES):
        q = at[k]; add(f"Bubble nozzle {k+1}", "vocal", "cartilage", shell(np.array([q, q + [0, 0, .010], q + [0, 0, .018]]), np.array([.0050, .0045, r0 + .0014]), .0012, 9), "bubble_nozzle"); Rb = (1.5*r0*S["sig_l"]/(S["rho_l"]*9.81))**(1/3); room = max(zs - q[2] - .022, .01); n = max(2, int(room/(2.6*Rb)))
        for i in range(min(n, 6)): b = q + [rng.normal(0, .0035), rng.normal(0, .0045), .022 + Rb + (room - 2*Rb)*i/max(min(n, 6) - 1, 1)]; add(f"Bubble {k+1}.{i+1}", "vocal", "bubble", ellipsoid(b, (Rb*1.05, Rb*1.05, Rb*.9), 7, 10), "bubble")
    return dict(pool_L=1e3*vol, depth_mm=1e3*(zs - zf))


def flute(B, sac):
    """Slit and edge at the mouth of the right sac; a channel on the inner wall brings the air."""
    add = B.P.add; mouth = sac.march([.040, -.02, 8.13], [.20, -.02, 8.13], .004); xe = mouth[0] - .002; z0 = 8.13 - .013; slit = np.array([xe, -.02, z0]); e, r, _ = B.edges[("Flute pipe", "voice chest")]; port = e[np.argmax(e[:, 2])]; path = [port]
    for z in np.linspace(port[2] + .02, z0 - .020, 9):
        h = sac.march([.02, -.02, z], [.22, -.02, z], sac.w + .008)
        if h is not None: path.append(h)
    path = resample(smooth(np.array([*path, slit + [.004, 0, -.008]]), 2), 26); add("Flute channel", "vocal", "airway wall", sweep(path, np.linspace(.0075, .0050, 26), 10), "flute_pipe")
    add("Flute slit", "vocal", "wet lip", sweep(np.array([slit - [0, .012, 0], slit + [0, .012, 0]]), .0022, 8, r2=.0065), "flute_slit"); add("Flute edge", "vocal", "cartilage", sweep(np.array([slit + [0, -.013, S["jet_len"]], slit + [0, .013, S["jet_len"]]]), .0011, 6, r2=.006), "flute_edge")
    return dict(jet_mm=1e3*S["jet_len"], channel_mm=1e3*length(path))


def lips(B):
    add = B.P.add; a = np.linspace(0, TAU + .12, 29)
    for s in (-1, 1):
        sd = "left" if s < 0 else "right"; q = outlet(s, 40)
        def frame(i): u = unit(q[min(i+1, 39)] - q[max(i-1, 0)]); e = unit(np.cross(u, [0, 0, 1.])); return u, e, np.cross(u, e)
        u, e, w = frame(39)
        for k, (rad, thick) in enumerate(((.0290, .0080), (.0215, .0060))): add(f"Wet lip {sd} {'outer' if k == 0 else 'inner'}", "vocal", "wet lip", sweep(q[-1] - u*.004 + u*.006*k + rad*(np.cos(a)[:, None]*e + .55*np.sin(a)[:, None]*w), thick, 9), "wet_lip")
        for k in range(4): i = 15 + 2*k; u, e, w = frame(i); add(f"Throat ring {sd} {k+1}", "vocal", "muscle", sweep(q[i] + (.0400)*(np.cos(a)[:, None]*e + np.sin(a)[:, None]*w), .0046, 7), "throat_ring")
        u, e, w = frame(39); ring = q[-1] - u*.004 + .029*(np.cos(a)[:, None]*e + .55*np.sin(a)[:, None]*w); root, r, _ = B.tap("nervous", ring, .0022); c = np.vstack((ring, ring + u*(-.006), .75*(ring - q[-1]) + q[-1])); B.branch(f"Wet lip {sd} · nerve branches", "nervous", "nerve", "organ_nerve", c, root, r, 6, False, [root*.5 + ring.mean(0)*.5 - u*.03], rmin=1.2e-4)
        root, r, _ = B.tap("arterial", ring, .0024); B.branch(f"Wet lip {sd} · artery branches", "arterial", "arterial wall", "fine_artery", c + .002, root, r, 6, False, [root*.5 + ring.mean(0)*.5 - u*.03 + [0, 0, .004]], rmin=1.2e-4)


def build(B):
    sacs = {s: Sac(B, s) for s in (-1, 1)}; rep = dict(drums=hammers(B, sacs), pool=pool(B, sacs[-1]), flute=flute(B, sacs[1])); lips(B); b = B.m["rep"]
    rep["volumes_L"] = {n: dict(body=round(b[o]["lumen_L"], 2), sound_model=round(1e3*S[k], 2)) for n, o, k in (("voice chest", "voice chest", "v_chest"), ("left echo sac", "resonator L", "v_resL"), ("right echo sac", "resonator R", "v_resR"))}
    B.m["voice"] = rep; B.log("voice organ done"); return rep
