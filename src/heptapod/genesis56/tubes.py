"""Walls with their real layers, gut lining, muscle spirals and the networks that feed the walls."""
import numpy as np
from heptapod.genesis55.core import TAU, sweep, resample, smooth, unit, frames, length, merge
from heptapod.genesis56.trees import polyline, join
from heptapod.genesis56.valves import shell

# outside to inside: (layer, tissue, share of the wall)
WALLS = {
    "artery": [("outer coat", "tendon", .28), ("muscle coat", "arterial wall", .56), ("inner lining", "lining", .16)],
    "vein": [("outer coat", "tendon", .50), ("muscle coat", "venous wall", .32), ("inner lining", "lining", .18)],
    "airway": [("outer coat", "tendon", .20), ("muscle coat", "muscle light", .30), ("cartilage coat", "airway wall", .28), ("lining", "mucosa", .22)],
    "gut": [("outer skin", "tendon", .08), ("long muscle", "muscle light", .20), ("ring muscle", "muscle", .30), ("support layer", "fascia", .18), ("lining", "mucosa", .24)],
    "urinary": [("outer coat", "tendon", .22), ("muscle coat", "muscle light", .48), ("lining", "lining", .30)],
    "ink": [("outer coat", "tendon", .25), ("muscle coat", "muscle", .40), ("pigment-tight lining", "ink wall", .35)],
    "fluid": [("outer coat", "tendon", .45), ("spring coat", "elastin", .30), ("lining", "hydraulic wall", .25)],
    "lymph": [("coat", "lymph", .7), ("lining", "lining", .3)]}


def layered(parts, name, system, kind, path, r, wall, fluid, info, group="body", sides=12, taper_wall=False):
    """Nested open shells plus the fluid core: a cut shows every coat."""
    path = np.asarray(path, float); r = np.broadcast_to(np.asarray(r, float), (len(path),)).copy(); at = r.copy(); w = wall*r/r.max() if taper_wall else np.full(len(r), wall)
    for k, (nm, mat, f) in enumerate(WALLS[kind]):
        parts.add(f"{name} · {nm}", system, mat, shell(path, at - (.02*w if k else 0), w*f*.96, sides if k == 0 else max(8, sides-2)), info, group=group); at = at - w*f
    if fluid: parts.add(f"{name} contents", system, fluid, sweep(path, at*.985, max(8, sides-2)), info, group=group, nested=False)
    return at


def spirals(path, r, pitch, starts=2, wire=.0006, sign=1, step=9, lift=.0004):
    """Muscle or elastic threads wound around a tube."""
    L = length(path); n = max(8, int(L/pitch*step)); q = resample(path, n); rr = np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(path)), np.broadcast_to(r, (len(path),))) + lift; t, a, b = frames(q); out = []
    for k in range(starts):
        w = sign*np.arange(n)*TAU/step + k*TAU/starts; out.append(polyline(q + rr[:, None]*(np.cos(w)[:, None]*a + np.sin(w)[:, None]*b), wire))
    return join(out)


def wall_feeders(path, r, every, wire=.0009, seed=0):
    """Vessels of the vessel wall: long threads with short side twigs."""
    rng = np.random.default_rng(seed); n = max(6, int(length(path)/every)); q = resample(path, n); rr = np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(path)), np.broadcast_to(r, (len(path),))) + wire; t, a, b = frames(q); out = []
    for k in range(3):
        w = k*TAU/3 + np.cumsum(rng.normal(0, .16, n)); P, R, Q = polyline(q + rr[:, None]*(np.cos(w)[:, None]*a + np.sin(w)[:, None]*b), wire); P, R, Q = list(P), list(R), list(Q)
        for i in range(1, n-1):
            for s in (-1, 1):
                at = i
                for h in (1, 2, 3):
                    x = w[i] + s*h*.33; P.append(q[i] + t[i]*every*.12*h + rr[i]*(np.cos(x)*a[i] + np.sin(x)*b[i])); R.append(wire*.55*(1-.22*h)); Q.append(at); at = len(P)-1
        out.append((np.array(P), np.array(R), np.array(Q)))
    return join(out)


def gut_lining(path, r_in, cut=(.12, .62)):
    """Ring folds and finger-like villi, dense at the start of the intestine and sparse at its end."""
    L = length(path); out, vil = [], []; s = 0.; q = resample(path, int(L/.01)); t, a, b = frames(q); n = len(q); rng = np.random.default_rng(3)
    while s < 1:
        gap = .035 if s < cut[0] else .055 if s < cut[1] else .11; i = min(n-1, int(s*n)); w = np.linspace(0, TAU*.80, 7) + rng.random()*TAU; h = r_in*(.90 - .10*np.sin(np.linspace(0, np.pi, 7))); out.append(polyline(q[i] + h[:, None]*(np.cos(w)[:, None]*a[i] + np.sin(w)[:, None]*b[i]), .0016))
        for k in range(9 if s < cut[0] else 5 if s < cut[1] else 2):
            x = rng.random()*TAU; i2 = min(n-1, i + rng.integers(1, 3)); d = np.cos(x)*a[i2] + np.sin(x)*b[i2]; vil.append(polyline(np.array([q[i2] + d*r_in*.99, q[i2] + d*r_in*.84]), .0009))
        s += gap/L
    return join(out), join(vil)


def gut_nerves(path, r, ring=.13):
    """The gut's own nerve net between the two muscle coats: three long threads tied by rings."""
    L = length(path); n = int(L/.045); q = resample(path, n); t, a, b = frames(q); out = []; every = max(2, int(ring/.045)); r = np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(path)), np.broadcast_to(r, (len(path),)))
    for k in range(3):
        w = k*TAU/3 + .25*np.sin(np.arange(n)*.4 + k); out.append(polyline(q + r[:, None]*(np.cos(w)[:, None]*a + np.sin(w)[:, None]*b), .0007))
    for i in range(0, n, every):
        w = np.linspace(0, TAU*.92, 8); out.append(polyline(q[i] + r[i]*(np.cos(w)[:, None]*a[i] + np.sin(w)[:, None]*b[i]), .0005))
    return join(out)
