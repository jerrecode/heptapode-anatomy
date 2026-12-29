"""Brain wiring and blood supply, links from every sense organ, and nerve endings."""
import numpy as np
from heptapod.genesis55 import plan as P, organs as O
from heptapod.genesis55.core import TAU, smooth, resample, unit
from heptapod.genesis56 import trees as F


def mesh_cloud(v, n, rng, deep=True):
    """Points inside a star-shaped mesh."""
    c = v.mean(0); q = v[rng.integers(0, len(v), n)].astype(float); return c + (q-c)*(.96*rng.random((n, 1))**(1/3) if deep else .985)


def fibres(a, b, k, spread, r, rng, bow=.0):
    """A bundle of separate fibres from cloud a to cloud b."""
    out = []
    for i in range(k):
        p, q = a[rng.integers(len(a))], b[rng.integers(len(b))]; m = (a.mean(0)+b.mean(0))/2 + rng.normal(0, spread, 3) + np.array([0, 0, bow]); out.append(F.polyline(smooth(np.array([p, p*.35+m*.65, q*.35+m*.65, q]), 1), r))
    return F.join(out)


def build(B):
    rng = np.random.default_rng(31); C, S = O.CAPSULE; lob = {p["name"]: p["v"] for p in B.P if p["material"] == "brain"}; cl = {k: mesh_cloud(v, 900, rng) for k, v in lob.items()}; base = C + [0, 0, -S[2] + .045]
    # two feeding rings at the brain base, so that one blocked artery does not starve the brain
    a = np.arange(15)*TAU/14
    for nm, sysn, mat, key, dz, r in (("arterial", "arterial", "arterial wall", "carotid", 0., .0075), ("venous", "venous", "venous wall", "cava.upper", .022, .0085)):
        ring = base + np.stack((.105*np.cos(a), .090*np.sin(a), np.full(15, dz)), 1); B.F.add(f"Brain base {nm} ring", sysn, mat, "brain_vessel", F.polyline(ring, r)); q = B.R[key][0]; e = q[np.abs(q[:, 2] - 8.60).argmin()]; f = ring[np.linalg.norm(ring - e, axis=1).argmin()]
        B.F.add(f"Brain base {nm} stem", sysn, mat, "brain_vessel", F.polyline(resample(smooth(np.array([e, [e[0]*.6, e[1]*.6, 8.67], f]), 2), 8), r*1.15))
        for k, c in cl.items():
            m = c.mean(0); s = ring[np.linalg.norm(ring - m, axis=1).argmin()]; w = c[F.nearest(s[None], c)[0]]; big = k.startswith(("Integ", "Vert")); o = 0 if nm == "arterial" else 1; mid = C + (s*.5 + w*.5 - C)*1.02
            B.F.add(f"{k} · {'artery' if o == 0 else 'vein'} branches", sysn, mat, "brain_vessel", F.grow(c[o::2], s, .0048 if big else .0026, 9 if big else 7, seed=len(B.F.items), stem=[mid, w], rmin=1e-4))
    core = cl["Integrative core"]
    for k, c in cl.items():                                # white matter
        if k == "Integrative core": continue
        n = 60 if k.startswith("Vert") else 22; B.F.add(f"Fibre tract · core to {k[0].lower()+k[1:]}", "nervous", "nerve fibre", "tract", fibres(core, c, n, .010, .0008, rng))
        B.F.add(f"{k} · fibre fans", "nervous", "nerve fibre", "tract", F.grow(c[::2], c.mean(0), .0022, 7, seed=len(B.F.items), rmin=1e-4))
    B.F.add("Integrative core · fibre fans", "nervous", "nerve fibre", "tract", F.grow(core, core.mean(0), .0040, 10, seed=77, rmin=1e-4)); B.F.add("Bridge between the vertical lobes", "nervous", "nerve fibre", "tract", fibres(cl["Vertical lobe, left"], cl["Vertical lobe, right"], 90, .008, .0008, rng, .02))
    for j in range(7):
        x = cl[f"Limb motor lobe {j+1}"]; y = cl[f"Limb motor lobe {(j+1) % 7+1}"]; B.F.add(f"Fibre tract · motor lobes {j+1}-{(j+1) % 7+1}", "nervous", "nerve fibre", "tract", fibres(x, y, 14, .006, .0007, rng)); r0 = C + O.polar(P.ANG[j], .17, -.265)*[1, .85, 1] - C*[1, 1, 0]*0
        B.F.add(f"Fibre tract · motor lobe {j+1} to leg cord", "nervous", "nerve fibre", "tract", fibres(x, r0 + rng.normal(0, .006, (40, 3)), 24, .006, .0009, rng))
    senses(B, cl, rng); B.log("brain and senses done")


def senses(B, cl, rng):
    C, S = O.CAPSULE; part = {p["name"]: p["v"].astype(float) for p in B.P if p["system"] == "sensory"}; mid = lambda j: P.ANG[j] + np.pi/7
    for j in range(7):
        ret = part[f"Eye {j+1} retina"]; c = ret.mean(0); nerve = next(p["v"] for p in B.P if p["name"] == f"Optic nerve {j+1}").astype(float); e = nerve[np.linalg.norm(nerve - c, axis=1).argsort()[:8]].mean(0)
        scl = part[f"Eye {j+1} sclera"]; ctr = scl.mean(0)
        for nm, sysn, mat, r, lv in (("retina arteries", "arterial", "arterial wall", .0011, 7), ("retina veins", "venous", "venous wall", .0013, 7), ("retina nerve fibres", "nervous", "nerve fibre", .0009, 8)):
            q = c + (ret[rng.integers(0, len(ret), 900)] - c); t = F.snap(F.grow(q, e, r, lv, seed=j, rmin=6e-5, fine=.02), ret, .010); B.F.add(f"Eye {j+1} {nm}", sysn, mat, "retina_net", t)
        lobe = cl[f"Optic lobe {j+1}"]; B.F.add(f"Optic nerve {j+1} fibres", "nervous", "nerve fibre", "tract", fibres(e + rng.normal(0, .004, (30, 3)), lobe, 30, .003, .0008, rng))
        for nm in ("arterial", "venous"):                  # eye supply taken from the nearest wall vessel
            root, r, s = B.tap(nm, scl, .0028); B.F.add(f"Eye {j+1} feeding {'artery' if nm == 'arterial' else 'vein'}", nm, "arterial wall" if nm == "arterial" else "venous wall", "retina_net", F.polyline(resample(np.array([root, root*.5+e*.5 + unit(ctr*[1, 1, 0])*.02, e]), 9), r*.8))
        ear = part[f"Ear {j+1} fluid coil"]; B.F.add(f"Ear {j+1} hair-cell nerves", "nervous", "nerve fibre", "ear_net", F.grow(ear[rng.integers(0, len(ear), 500)], ear.mean(0), .0016, 8, seed=j, rmin=6e-5, fine=.02))
        dr = part[f"Ear {j+1} drum"]; dr = dr - .009*unit(dr - C); B.F.add(f"Ear {j+1} drum nerves", "nervous", "nerve fibre", "ear_net", F.snap(F.grow(dr, dr[0], .0008, 6, seed=j, rmin=6e-5, fine=.02), dr, .012))
        for nm in ("Smell pit", "Pheromone pit", "Heat pit"):   # these had no link to the brain before
            v = part[f"{nm} {j+1}"]; c = v.mean(0); tip = v[np.linalg.norm(v[:, :2], axis=1).argmin()]; d = unit(tip - C); on = C + d/np.linalg.norm(d/(S+.022)); goal = core_pt = C + d*S*.35
            B.F.add(f"{nm} nerve {j+1}", "nervous", "nerve", "pit_nerve", F.polyline(resample(smooth(np.array([goal, on, on*.5 + tip*.5 + [0, 0, .012], tip]), 2), 14), .0030)); B.F.add(f"{nm} {j+1} endings", "nervous", "nerve fibre", "pit_nerve", F.snap(F.grow(v[rng.integers(0, len(v), 400)], tip, .0018, 7, seed=j, rmin=6e-5, fine=.02), v, .008))
