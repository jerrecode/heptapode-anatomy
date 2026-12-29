"""What V59 changes in the V56 body plan before it is packed and routed."""
import numpy as np
from heptapod.genesis55 import plan as P, organs as O
from heptapod.genesis55.core import length, resample, smooth, surface_nets, volume
from heptapod.genesis56 import variant as V56
from heptapod.voice57.organ import BASE, LISTS

HAMMER_Y, HAMMER_Z = .150, (7.930, 8.090, 8.203)            # three hammers behind the windpipe
JOINED = V56.JOINED | {f"{a}|{b}" for x, y in (("hammer unit", "hammer unit"), ("hammer post", "hammer unit"), ("hammer post", "trachea"), ("voice outlet", "trachea"), ("voice outlet", "voice outlet"), ("hammer post", "voice outlet")) for a, b in ((x, y), (y, x))}
TUNES = 5                                                    # rounds on the shared grid, then polish() works organ by organ
POST = np.array([[0, .030, 7.805], [0, .130, 7.812], [0, .232, 7.835], [0, .247, 7.930], [0, .220, 8.090], [0, .200, 8.200], [0, .186, 8.248], [0, .110, 8.262], [0, .040, 8.262]])      # cartilage post that carries the hammers


def outlet(s, n=24):
    """Way of one voice tube from the windpipe to the skin."""
    th = O.wall_angle(P.ANG[0] + s*.30, 8.36); return resample(smooth(np.array([[0, -.02, 8.26], [s*.03, -.10, 8.34], P.on_wall(th, 8.36, .22), P.on_wall(th, 8.36, .001)]), 3), n)


def sizes(M):
    b = V56.sizes(M); b["intestine_region"] *= 1.25; return b   # room for the full 50 m of gut (V56 had 43 m)


def fixed(b):
    R = V56.fixed(b)
    for k in range(3):                                       # reserved room: plates, rims and the funnels towards both sacs
        r = LISTS["pl_r"][k] + .010; q = np.array([[-.125, HAMMER_Y - .030, HAMMER_Z[k]], [-.050, HAMMER_Y, HAMMER_Z[k]], [.050, HAMMER_Y, HAMMER_Z[k]], [.125, HAMMER_Y - .030, HAMMER_Z[k]]]); R[f"hammer unit{k}"] = (q, np.array([r*.70, r, r, r*.70]), "vocal")
    R["hammer post"] = (POST, np.array([.044, .026, .015, .013, .013, .013, .015, .028, .044]), "vocal")
    for k, s in enumerate((-1, 1)): R[f"voice outlet{k}"] = (outlet(s), .0420, "vocal")      # V56 let these two tubes run through the exhaust sacs
    return R


def specs(b):
    S = V56.specs(b)
    for o in S:
        if o["volume"] < .0035 and o["name"] != "thyroid gland": o["steep"] = 2.5
        if o["name"] == "thyroid gland": o["blobs"] = [((0, -.16, 7.96), (.08, .04, .06))]      # moved to the front of the windpipe
        if o["name"] == "voice chest": o["volume"] = BASE["v_chest"] + .0038          # gas of the sound model plus the wall
        if o["name"].startswith("resonator"): s = -1 if o["name"].endswith("L") else 1; o["blobs"] = [((s*.215, .01, 8.08), (.10, .11, .17))]; o["volume"] = (BASE["v_resL"] if s < 0 else BASE["v_resR"]) + (.0025 if s < 0 else .00142)
    return S


def trees(tree, c):
    V56.trees(tree, c); own, port, duct = c["own"], c["port"], c["duct"]
    tree("Bubble pipe", "vocal", [port("resonator L", own["voice chest"])], duct(.0085), "airway wall", [("voice chest", 1)])
    tree("Flute pipe", "vocal", [port("resonator R", own["voice chest"])], duct(.0075), "airway wall", [("voice chest", 1)])


def after_relax(flat, paths, radii):
    """Where two vessels still press into each other they flatten a little, as soft tubes do. At most 18 %."""
    out = [np.array(r, float) for r in radii]; done = []
    for i in range(len(flat)):
        for j in range(i):
            if flat[i][0] is flat[j][0]: continue
            a, b = paths[i], paths[j]
            if np.any(a.max(0) + .1 < b.min(0)) or np.any(b.max(0) + .1 < a.min(0)): continue
            d = np.linalg.norm(a[:, None] - b[None], axis=-1); o = out[i][:, None] + out[j][None] + .001 - d
            if o.max() <= 0: continue
            for q, k, other in ((a, i, 1), (b, j, 0)): need = np.maximum(o.max(other), 0)/2; need = np.maximum(need, .5*(np.r_[need[1:], 0] + np.r_[0, need[:-1]])); out[k] = np.maximum(out[k] - need, .82*np.asarray(radii[k]))
            done.append((flat[i][2], flat[j][2], float(o.max())))
    return paths, out, done


def coil(field, lo, hi, b):
    """Try a few loop spacings and starting heights and keep the coil whose length fits the food best. Loops stay at least 2 mm apart."""
    best = None
    for k in (1., .99, .98, .97, .96):
        for dz in (0., .02, .04):
            q = O.fill_tube(field, lo, hi - [0, 0, dz], b["r_int_out"], max(b["pitch_int"]*k, 2*b["r_int_out"] + .002)); e = abs(length(smooth(q, 1)) - b["L_int"])
            if best is None or e < best[0]: best = (e, q)
    return best[1]


def polish(K, extra, tol=.03, rounds=5, skip=()):
    """Last size correction, organ by organ on its own fine grid. The rounds before share one coarse grid, which is too rough for small glands."""
    own = K.voxels(.02)
    def grid(i):                                            # as fine as the grid that the organ is meshed on later
        lo, hi = K.bbox(i); q = own[K.O[i]["name"]]; h = .0085 if K.O[i]["volume"] < .0025 else max(.0115, min(.040, float(np.prod(hi - lo))**(1/3)/17)); lo, hi = np.maximum(lo, q.min(0) - .07), np.minimum(hi, q.max(0) + .07); p, l, _ = O.grid(lo - 2*h, hi + 2*h, h); return p, l, h
    err = {}
    for r in range(rounds):
        worst = 0.; own.update(K.voxels(.02))
        for i, o in sorted(enumerate(K.O), key=lambda x: -x[1]["volume"]):         # big ones first: a small gland must not suffer from its neighbour's correction
            if o["name"] in skip: continue
            p, l, h = grid(i); count = lambda f: float(np.clip(.5 - f/h, 0, 1).sum())*h**3; f = O.largest(K.field(i, p, extra))
            bias = 1. if o["name"] == "intestine" else float(volume(*surface_nets(f, l, h, relax=3 if "sac" in o["name"] else 1)))/max(count(f), 1e-9)      # smoothing the mesh costs a little volume
            vol = lambda: bias*count(O.largest(K.field(i, p, extra)))/o["volume"] - 1
            e = vol(); worst = max(worst, abs(e))
            if abs(e) > tol:                                # bisection on the growth weight of this organ alone
                w0 = K.w[i]; a, b = (w0 - .03, w0) if e > 0 else (w0, w0 + .03)
                for _ in range(6):
                    K.w[i] = (a + b)/2; e = vol(); a, b = (a, K.w[i]) if e > 0 else (K.w[i], b)
            err[o["name"]] = e
        if worst < 2*tol: break                           # nobody moved by much, so nobody upset a neighbour
    return err
