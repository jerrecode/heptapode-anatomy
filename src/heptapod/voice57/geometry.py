"""3D parts of the compound voice organ, in the body coordinates of V56 and with the sizes the simulation uses."""
import numpy as np
from heptapod.genesis55 import plan as P, organs as O
from heptapod.genesis55.core import TAU, sweep, ellipsoid, resample, smooth, unit, loft, orient, surface_nets, grid
from heptapod.genesis56.valves import shell
from heptapod.voice57.organ import BASE as B, NOZZLES

X0, Y0 = 0., -.02
COLORS = {"airway wall": "8fbccb", "muscle": "b04a4c", "fold": "e08f8a", "elastic membrane": "bcd9e2", "liquid": "3fb8a8", "cartilage": "a9cfd3", "bubble": "e9fbf8", "lip": "c65a5c"}


def bag(c, volume, stretch, wall=.008, cut=1.0):
    """Hollow sac of the given gas volume with a wedge taken out at the front, so that the inside can be seen."""
    r = (3*volume/(4*np.pi*np.prod(stretch)))**(1/3)*np.array(stretch); t = np.linspace(.02, np.pi - .02, 26); phi = np.linspace(-np.pi/2 + cut, 1.5*np.pi - cut, 40); rings = []
    for a in phi:
        q = lambda e, th: np.stack(((r[0]+e)*np.sin(th)*np.cos(a), (r[1]+e)*np.sin(th)*np.sin(a), (r[2]+e)*np.cos(th)), 1); rings.append(np.asarray(c) + np.vstack((q(wall, t), q(0., t[::-1]))))
    return orient(*loft(np.array(rings))), r


def fold(z, s, thick, depth, length):
    """One fold: anchored on the wall, free edge at the midline."""
    x = np.array([[s*.049, -.012-thick], [s*(.014+depth), -thick*.9], [s*.006, -thick*.45], [s*.004, 0], [s*(.012+depth), thick*.30], [s*.049, thick*.8]]); y = np.linspace(-length/2, length/2, 11); e = .25 + .75*np.sqrt(np.clip(1 - (2*y/length)**2, 0, 1))
    rings = [np.stack((s*.049 + (x[:, 0] - s*.049)*k, np.full(6, Y0 + t), z + x[:, 1]), 1) for t, k in zip(y, e)]; v, f = loft(np.array(rings)); return orient(v, f)


def build():
    parts = []; add = lambda n, m, mesh, why: parts.append(dict(name=n, material=m, v=np.asarray(mesh[0], np.float32), f=np.asarray(mesh[1], np.int32), why=why)); z1, z2, zt = 7.86, 8.05, 8.26
    tr = np.array([[X0, Y0, z] for z in np.linspace(z1 - B["l_t1"], zt, 30)]); ring = np.linspace(.9, TAU - .9, 24) - np.pi/2
    for i, z in enumerate(np.linspace(z1 - B["l_t1"] + .02, zt - .02, 12)):
        if min(abs(z-z1), abs(z-z2)) > .024: add(f"Windpipe ring {i+1}", "cartilage", sweep(np.stack((X0 + .056*np.cos(ring), Y0 + .056*np.sin(ring), np.full(24, z)), 1), .0055, 7), "Keeps the tube open.")
    half = np.linspace(0, np.pi, 15); back = lambda r: np.stack([np.stack((X0 + r*np.cos(half), Y0 + r*np.sin(half), np.full(15, z)), 1) for z in tr[:, 2]])
    a, b = back(B["r_trachea"]), back(B["r_trachea"] + .005); add("Windpipe wall", "airway wall", orient(*loft(np.concatenate((a, b[:, ::-1]), 1))), "Cut open at the front.")
    for nm, z, da, dp, L in (("Deep fold", z1, B["d1a"] + B["d1b"], B["dep1"], B["L1"]), ("Upper fold", z2, B["d2a"] + B["d2b"], B["dep2"], B["L2"])):
        for s in (-1, 1): add(f"{nm} {'left' if s < 0 else 'right'}", "fold", fold(z, s, da, dp, L), "Beats in the breath.")
    m, r = bag((X0, Y0, z1 - B["l_t1"] - .150), B["v_chest"], (1.15, 1.05, 1.0)); add("Air chest", "elastic membrane", m, "Stores breath under pressure.")
    for j in range(7): t = P.ANG[j]; c = np.array([X0, Y0, z1 - B["l_t1"] - .150]); d = np.array([np.cos(t), np.sin(t), -.35]); d /= np.linalg.norm(d); add(f"Air feed {j+1}", "airway wall", shell(np.array([c + d*(np.linalg.norm(r)*.52 + k) for k in (0, .05, .10)]), np.full(3, .016), .003, 10), "One-way flap from an air sac.")
    boxes = {}
    for s, v in ((-1, B["v_resL"]), (1, B["v_resR"])):
        nm = "left" if s < 0 else "right"; st = (.80, .80, 1.35); rr = (3*v/(4*np.pi*np.prod(st)))**(1/3)*np.array(st); c = np.array([X0 + s*(.049 + B["l_neck"] + rr[0]), Y0, 8.12]); m, rr = bag(c, v, st); boxes[s] = (c, rr); add(f"Resonator {nm}", "elastic membrane", m, "Echo chamber. Its wall also pushes sound through the skin."); add(f"Resonator neck {nm}", "airway wall", shell(np.array([[X0 + s*.047, Y0, 8.12], [X0 + s*(.052 + B["l_neck"]), Y0, 8.12]]), np.full(2, .020), .004, 14), "Muscle gate between windpipe and resonator.")
    c, rr = boxes[-1]; zf = c[2] - rr[2]; zs = zf + B["trap_h"] + .010; p, l, _ = grid(c - rr - .02, c + rr + .02, .009); g = np.maximum((np.linalg.norm((p - c)/(rr - .001), axis=-1) - 1)*rr.min(), p[..., 2] - zs); add("Bubble pool", "liquid", surface_nets(g, l, .009, relax=1), "Slimy liquid. Gas from the air chest breaks into ringing bubbles here."); rng = np.random.default_rng(4)
    for k, r0 in enumerate(NOZZLES):
        x = c[0] + (k-2.5)*.020; q = np.array([[x, Y0, zf - .035], [x, Y0, zf + .004], [x, Y0, zf + .016]]); add(f"Bubble nozzle {k+1}", "cartilage", shell(q, np.array([.006, .006, r0 + .0016]), .0014, 9), f"Opening {2e3*r0:.1f} mm wide. Wider ones make lower notes."); Rb = (1.5*r0*B["sig_l"]/(B["rho_l"]*9.81))**(1/3)
        for i in range(3): add(f"Bubble {k+1}.{i+1}", "bubble", ellipsoid((x + rng.normal(0, .004), Y0 + rng.normal(0, .006), zf + .022 + .019*i + .004*rng.random()), (Rb*1.05, Rb*1.05, Rb*.9), 7, 10), "Rings like a tiny bell.")
    c, rr = boxes[1]; xe = X0 + .049 + B["l_neck"]*.5; zg = 8.12 - .020; add("Flute slit", "lip", sweep(np.array([[xe, Y0 - .012, zg - .016], [xe, Y0 + .012, zg - .016]]), .0022, 8, r2=.007), "Blows a thin jet across the mouth of the right resonator."); add("Flute edge", "cartilage", sweep(np.array([[xe, Y0 - .013, zg - .016 + B["jet_len"]], [xe, Y0 + .013, zg - .016 + B["jet_len"]]]), .0011, 6, r2=.006), "The jet flips over this edge.")
    for s in (-1, 1):
        nm = "left" if s < 0 else "right"; th = O.wall_angle(P.ANG[0] + s*.30, 8.36); q = resample(smooth(np.array([[X0, Y0, zt], [s*.03, -.10, 8.34], P.on_wall(th, 8.36, .22), P.on_wall(th, 8.36, .001)]), 3), 24); add(f"Voice outlet {nm}", "airway wall", shell(q, np.full(24, B["r_out"] + .004), .004, 18), "Leads the sound to the skin."); a = np.linspace(0, TAU + .12, 27); u = unit(q[-1] - q[-2]); e = unit(np.cross(u, [0, 0, 1.])); w = np.cross(u, e)
        for k, (rad, thick) in enumerate(((.028, .0080), (.021, .0060))): add(f"Wet lip {nm} {k+1}", "lip", sweep(q[-1] + u*(.002 + .007*k) + rad*(np.cos(a)[:, None]*e + .55*np.sin(a)[:, None]*w), thick, 9), "Puckered wet ring. It flutters, clicks and rattles.")
        i = 11; u = unit(q[i+1] - q[i-1]); e = unit(np.cross(u, [0, 0, 1.])); w = np.cross(u, e)
        for k in range(4): add(f"Throat ring {nm} {k+1}", "muscle", sweep(q[i] + u*(k-1.5)*.017 + (B["r_out"] + .009)*(np.cos(a)[:, None]*e + np.sin(a)[:, None]*w), .0052, 7), "Narrows the outlet and changes the vowel.")
    return parts

