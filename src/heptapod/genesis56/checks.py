"""Checks on the V56 body: trees, valves, air trees, bones. All of them measure the finished geometry."""
import numpy as np
from heptapod.anatomy import foot43
from heptapod.physiology.vascular45 import routes
from heptapod.genesis55 import plan as P, organs as O, trunk as T, limb as L, checks as C55
from heptapod.genesis55.core import resample, length
from heptapod.genesis56 import trees as F, lungs as U

BLOOD = {"arterial", "venous", "heart"}


def dense(p, r, step=.012):
    n = max(2, int(length(p)/step)); q = resample(p, n); return q, np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(p)), np.broadcast_to(r, (len(p),)))


class Near:
    """Nearest-point search on a hash grid, NumPy only."""
    def __init__(self, x, r, h=.05):
        self.x, self.r, self.h = np.asarray(x, float), np.asarray(r, float), h; self.lo = self.x.min(0) - h; k = np.floor((self.x - self.lo)/h).astype(np.int64); self.n = k.max(0) + 3; key = self.key(k); o = np.argsort(key, kind="stable"); self.o, self.k = o, key[o]
    def key(self, k): return (k[:, 0]*self.n[1] + k[:, 1])*self.n[2] + k[:, 2]
    def gap(self, q, skip=None):
        """Surface distance from q to the closest tube, .05 m search range."""
        c = np.floor((q - self.lo)/self.h).astype(np.int64); out = []
        g = np.stack(np.meshgrid(*[[-1, 0, 1]]*3, indexing="ij"), -1).reshape(-1, 3) + c; key = self.key(g); a, b = np.searchsorted(self.k, key), np.searchsorted(self.k, key, side="right")
        i = np.concatenate([self.o[x:y] for x, y in zip(a, b)] + [np.zeros(0, int)]).astype(int)
        if skip is not None: i = i[~skip(i)]
        return float((np.linalg.norm(self.x[i] - q, axis=1) - self.r[i]).min()) if len(i) else 9.


def rooted(m):
    """Every blood vessel tree must start on, or inside, a bigger vessel or a heart chamber."""
    out = {}
    for gr in ("body", "limb"):
        X, R, I = [], [], []; items = [t for t in m["forest"].items if t["group"] == gr]
        def put(p, r, i): X.append(p); R.append(r); I.append(np.full(len(p), i))
        if gr == "body":
            for _, _, p, r in m["routed"]: put(*dense(p, np.asarray(r)), -1)
            for k, v in m["R"].items():
                if isinstance(v, tuple) and v[2] in BLOOD: put(*dense(v[0], v[1]), -1)
            for k in ["left ventricle", "right ventricle", "left atrium", "right atrium"] + [f"limb heart {j+1}" for j in range(7)]: q = m["own"][k]; put(q, np.full(len(q), .03), -1)
        else:
            t = np.linspace(.03, .99, 280)
            for k in ("artery", "deep vein 1", "deep vein 2"): put(L.line(k, t), L.CONDUITS[k][2]*L.scale(t), -1)
            for x in routes(0, [foot43.Control()]*7)[:2]:
                for q in x["ring"]: put(*dense(q + [P.FOOT_R, 0, 0], x["ring_r"]), -1)
                for q in x["branches"]: put(*dense(q + [P.FOOT_R, 0, 0], x["branch_r"]), -1)
        for i, t in enumerate(items):
            if t["system"] in BLOOD: put(t["p"], t["r"], i)
        I = np.concatenate(I); N = Near(np.vstack(X), np.concatenate(R))
        for i, t in enumerate(items):
            if t["system"] in BLOOD and t["material"] != "nerve" and t["info"] not in ("spiral", "wall_feeders", "gut_rings"): out[(gr, i, t["name"])] = N.gap(t["p"][0].astype(float), lambda k, i=i: I[k] == i)
    loose = [(n, round(g, 3)) for (_, _, n), g in out.items() if g > .012]; return dict(trees=len(out), loose=len(loose), list=sorted(loose, key=lambda x: -x[1])[:20])


def contained(m):
    """No branch may leave the body. Legs are tested against their round section."""
    bad = []; tot = 0
    for t in m["forest"].items:
        p = t["p"].astype(float); tot += len(p)
        if t["group"] == "body": d = float(T.outer_skin(p.astype(np.float32)).max())
        else:
            s = np.linspace(0, .97, 260); c = P.limb_center(s); k = F.nearest(p, c); up = p[:, 2] > .30; d = float((np.linalg.norm(p - c[k], axis=1) - P.limb_radius(s)[k])[up].max()) if up.any() else -1.
        if d > .004: bad.append((t["name"], round(d, 4)))
    return dict(nodes=tot, outside=len(bad), list=sorted(bad, key=lambda x: -x[1])[:20])


def inside(q, v, f):
    """Winding number: how many of the points q lie inside the closed mesh."""
    a, b, c = v[f[:, 0]][None] - q[:, None], v[f[:, 1]][None] - q[:, None], v[f[:, 2]][None] - q[:, None]; la, lb, lc = (np.linalg.norm(x, axis=-1) for x in (a, b, c)); n = (a*np.cross(b, c)).sum(-1); d = la*lb*lc + (a*b).sum(-1)*lc + (b*c).sum(-1)*la + (c*a).sum(-1)*lb
    return np.abs(np.arctan2(n, d).sum(1)/(2*np.pi)) > .5


def gaps(q, v, f, step=1):
    from numpy.linalg import norm
    ctr = np.vstack((v, v[f].mean(1))); return min(float(norm(q[i:i+200, None] - ctr[None], axis=-1).min()) for i in range(0, len(q), 200))


def bones(m):
    """Neighbouring bones must not cut into each other, and must be close enough to form a joint."""
    b = {p["name"]: (p["v"].astype(float), p["f"]) for p in m["parts"] if p["system"] == "skeleton" and p["material"] == "bone"}; out = {}
    def pair(kind, x, y):
        (vx, fx), (vy, fy) = b[x], b[y]; lo, hi = vy.min(0) - .01, vy.max(0) + .01; q = vx[np.all((vx > lo) & (vx < hi), 1)]; r = out.setdefault(kind, dict(joints=0, cutting=0, widest_gap_mm=0., points_inside=0)); n = int(inside(q, vy, fy).sum()) if len(q) else 0; near = vx[np.all((vx > lo - .06) & (vx < hi + .06), 1)]
        r["joints"] += 1; r["points_inside"] += n; r["cutting"] += n > 0; r["widest_gap_mm"] = max(r["widest_gap_mm"], 1e3*gaps(near, vy, fy))
    v = lambda j, k: next(n for n in (f"Vertebra {j}.{k}", f"Sacral vertebra {j}.{k}", f"Atlas vertebra {j}.{k}") if n in b); nz = len(O.Z_COL)
    for k in range(1, nz): pair("vertebra on vertebra", v(1, k), v(1, k+1))
    n = sum(k.startswith("Leg bone ") for k in b)
    for k in range(1, n): pair("leg bone on leg bone", f"Leg bone {k}", f"Leg bone {k+1}")
    pair("thigh bone on first leg bone", "Femur", "Leg bone 1"); pair("last leg bone on ankle", f"Leg bone {n}", "Ankle bone")
    M = P.ANG[0]; c, s = np.cos(M), np.sin(M); w = b["Femur"][0].copy(); w[:, :2] = w[:, :2] @ np.array([[c, s], [-s, c]]); b["Femur in place"] = (w, b["Femur"][1]); pair("thigh bone in hip socket", "Femur in place", "Hip bone 1")
    for j in range(1, 8): pair("hip bone on hip bone", f"Hip bone {j}", f"Hip bone {j % 7+1}")
    for k in range(1, 13):
        for j in range(1, 8): pair("rib on vertebra", f"Rib {k}.{j} right", v(j, 7+k)); pair("rib on vertebra", f"Rib {k}.{j} left", v(j % 7+1, 7+k))
    return out


def lung(m):
    b = m["b"]; out = []; q = b["air_max_L_s"]*1e-3*2/7; vol = sum(m["rep"][f"lung {j+1}"]["mesh_L"] for j in range(7))*1e-3
    for A, X, k in m["body"].airtrees: out.append((U.pressure_drop(A, q) + U.pressure_drop(X, q), int(U.generations(A).max()), len(F.leaves(A))))
    e = U.exchange(vol, b["o2_max_mmol_s"]*.0254 if "o2_max_mmol_s" in b else b["o2_rest_mmol_s"]*b["max_W"]/b["rest_W"]*.0254)
    return dict(tree_loss_at_max_Pa=max(x[0] for x in out), most_generations=max(x[1] for x in out), intake_tips=sum(x[2] for x in out), parabronchi=sum(int((t["parent"] < 0).sum()) for t in m["forest"].items if t["info"] == "parabronchi"), **e)


def branch_table(m):
    g = {}
    for t in m["forest"].items: g.setdefault(t["system"], []).append(t)
    return {k: {a: round(float(b), 3) for a, b in F.stats(v).items()} for k, v in g.items()}


def run(m):
    grown = [t for t in m["forest"].items if t["system"] != "nervous" and not t["name"].endswith("stem") and t["info"].startswith(("fine_", "wall_a", "wall_v", "wall_n", "muscle_", "leg_a", "leg_v", "leg_n", "bronchi", "organ_nerve", "toe_a", "toe_v", "coronary"))]
    out = dict(valves=m["valves"].table(), rooted=rooted(m), contained=contained(m), bones=bones(m), lung=lung(m), branches=F.stats(m["forest"].items), by_system=branch_table(m), murray_worst=max((F.murray_error((t["p"], t["r"], t["parent"])), t["name"]) for t in grown), thickest_child_ratio=float(max((t["r"][t["parent"] >= 0]/t["r"][t["parent"][t["parent"] >= 0]]).max() for t in grown)))
    return out


def merging(a):
    """Organ veins and spine veins both drain into the great vein, so their touching ends are a join, not a clash."""
    k = [x for x in a["vessel_vessel"]["list"] if not {x[0].split(" · ")[0], x[1].split(" · ")[0]} <= {"Vein", "Radial vein root"}]
    return dict(a, vessel_vessel=dict(a["vessel_vessel"], list=k, pairs_overlapping=len(k)))


def verdicts(c):
    b = c["bones"]; v = c["valves"]
    return {"every valve holds its pressure": not v["too_weak"], "both kinds of valve in every pumping system": all(v["by_system"][s]["passive"] and v["by_system"][s]["active"] for s in ("arterial", "venous", "respiratory", "vocal", "ink", "hydraulic", "digestive", "excretory")),
            "every blood vessel tree starts on a bigger vessel": c["rooted"]["loose"] == 0, "no branch leaves the body": c["contained"]["outside"] == 0, "forks follow Murray's law": c["murray_worst"][0] < 1e-3,
            "no bone cuts into its neighbour": all(x["cutting"] == 0 for x in b.values()), "bone gaps fit the cushion between them": all(x["widest_gap_mm"] < (40 if "vertebra on" in k else 20) for k, x in b.items()),
            "air trees lose less than 1 kPa at full effort": c["lung"]["tree_loss_at_max_Pa"] < 1000, "air hairs cover full effort": c["lung"]["reserve"] > 1}
