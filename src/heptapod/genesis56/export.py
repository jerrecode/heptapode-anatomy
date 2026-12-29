"""Files of the V56 release: report, single-file 3D viewer with every branch, GLB, cross-sections."""
import base64
import json
import zlib
from pathlib import Path
import numpy as np
from heptapod.genesis55 import plan as P, build as B55, export as E55
from heptapod.genesis55.core import volume
from heptapod.genesis55.info import INFO as OLD_INFO
from heptapod.genesis56 import trees as F, checks as C, variant
from heptapod.genesis56.info import INFO as NEW_INFO, COLORS as NEW_COLORS

SYSTEMS = E55.SYSTEMS
COLORS = {**E55.COLORS, **NEW_COLORS}
INFO = {**OLD_INFO, **NEW_INFO}
VALVE = {"passive_valve", "active_valve", "sealing_fold", "sinus", "motor_loop"}
INNER = ("inner lining", "muscle coat", "cartilage coat", "lining", "long muscle", "ring muscle", "support layer", "spring coat", "contents")
THREADS = {"spiral", "spongy", "motor_loop", "filter_hairs", "villi", "gut_folds", "organ_muscle", "bladder_muscle", "ink_ejector", "ink_lining", "air_chamber"}      # drawn as threads, but not branches
SIZES = (4e-3, 1.5e-3, 6e-4)                               # m, branch radius limits of the detail levels


def layer(p):
    """0 always drawn, 1 toe details, 2 inside of tubes, 3 valves. The viewer skips what cannot be seen."""
    if p["info"] in VALVE: return 3
    if p["info"].startswith(("digit_", "touch")) and p["info"] != "digit_skin": return 1
    return 2 if p["name"].endswith(INNER) and " " in p["name"] else 0


def sphere(v):
    lo, hi = v.min(0), v.max(0); c = (lo+hi)/2; return [round(float(x), 3) for x in c] + [round(float(np.linalg.norm(v - c, axis=1).max()), 3)]


def pack_trees(items, first_id):
    """Sort nodes by system, thickness and place, so that the viewer can skip whole runs."""
    p = np.vstack([t["p"] for t in items]); r = np.concatenate([t["r"] for t in items]); off = np.cumsum([0] + [len(t["p"]) for t in items]); q = np.concatenate([np.where(t["parent"] < 0, np.arange(len(t["p"])), t["parent"]) + o for t, o in zip(items, off)]); tid = np.repeat(np.arange(len(items)), np.diff(off)); sy = np.array([SYSTEMS.index(t["system"]) for t in items])[tid]
    size = np.digitize(-r, [-x for x in SIZES]); cell = np.floor((p - p.min(0))/[1.3, 1.3, .8]).astype(int); key = np.lexsort((np.arange(len(p)), cell[:, 0], cell[:, 1], cell[:, 2], size, sy)); new = np.empty(len(p), np.int64); new[key] = np.arange(len(p)); lab = np.stack((sy, size, *cell.T), 1)[key]; cutp = np.r_[0, np.flatnonzero(np.any(np.diff(lab, axis=0) != 0, 1)) + 1, len(p)]
    P_, R_, Q_, T_ = p[key], r[key], new[q[key]], tid[key] + first_id; lo, hi = P_.min(0), P_.max(0); g = np.round((P_ - lo)/(hi - lo)*65535).astype(np.int32); chunks = []
    for a, b in zip(cutp[:-1], cutp[1:]): chunks.append([int(lab[a, 0]), int(a), int(b-a), *sphere(np.vstack((P_[a:b], P_[Q_[a:b]]))), float(f"{R_[a:b].max():.2e}")])
    d = np.diff(np.vstack((np.zeros((1, 3), np.int32), g)), axis=0).astype(np.int16).view(np.uint16); pb = d.T.astype("<u2").reshape(-1).view(np.uint8).reshape(-1, 2).T.tobytes(); rb = np.clip(np.round(np.log(R_/1e-4)/.0225), 0, 255).astype(np.uint8).tobytes()
    x = np.arange(len(p)) - Q_; z = np.where(x >= 0, 2*x, -2*x-1).astype("<u4"); jb = z.view(np.uint8).reshape(-1, 4).T[:3].tobytes(); tb = np.diff(np.r_[0, T_]).astype(np.int16).view(np.uint16).astype("<u2").view(np.uint8).reshape(-1, 2).T.tobytes(); assert z.max() < 2**24
    return dict(n=len(p), lo=lo.tolist(), hi=hi.tolist(), chunks=chunks), [pb, rb, jb, tb]


def viewer(m, report, path, colors=COLORS, info=INFO, template="viewer56.template.html", extra=None):
    parts, items = m["parts"], m["forest"].items; mats, infos = sorted(colors), sorted(info); log = m["valves"].log; vid = {v["name"]: i for i, v in enumerate(log)}; meta, blobs, groups = [], [], {}
    def valve(p):
        if p["info"] not in VALVE: return -1
        n = p["name"]
        while n not in vid:
            if " " not in n: return -1
            n = n.rsplit(" ", 1)[0]
        return vid[n]
    band = lambda p: int(p["v"][:, 2].mean()/1.1); key = lambda p: (SYSTEMS.index(p["system"]), layer(p), band(p))
    for gr in ("body", "limb"):
        ps = sorted((p for p in parts if p["group"] == gr), key=key); V = np.vstack([p["v"] for p in ps]); lo, hi = V.min(0), V.max(0); q = np.round((V - lo)/(hi - lo)*65535).astype(np.int32); idx, ids, ranges = [], [], []; off = at = 0; run = None; box = []; first = len(meta)
        for p in ps:
            pid = len(meta); vol = volume(p["v"].astype(float), p["f"]); c = p["v"].mean(0); span = float(np.linalg.norm(p["v"].max(0) - p["v"].min(0)))
            meta.append([p["name"], SYSTEMS.index(p["system"]), mats.index(p["material"]), infos.index(p["info"]), round(abs(float(vol))*1e3, 3 if abs(vol) < .001 else 1)] + [round(float(x), 3) for x in c] + [round(span, 3), valve(p)]); idx.append(p["f"].ravel() + off); off += len(p["v"]); ids.append(np.full(len(p["v"]), pid, np.uint16))
            if key(p) != run: ranges.append([*key(p)[:2], at, 0]); box.append([]); run = key(p)
            ranges[-1][3] += int(p["f"].size); box[-1].append(p["v"]); at += p["f"].size
        ranges = [r + sphere(np.vstack(b)) for r, b in zip(ranges, box)]; I = np.concatenate(idx).astype(np.int64); d = np.diff(np.r_[0, I]); z = np.where(d >= 0, 2*d, -2*d-1).astype("<u4"); zb = z.view(np.uint8).reshape(-1, 4).T.tobytes(); dq = np.diff(np.vstack((np.zeros((1, 3), np.int32), q)), axis=0).astype(np.int16).view(np.uint16); qb = dq.T.astype("<u2").reshape(-1).view(np.uint8).reshape(-1, 2).T.tobytes()
        its = [t for t in items if t["group"] == gr]; tree, tb = pack_trees(its, len(meta))
        for t in its:
            k = np.flatnonzero(t["parent"] >= 0); L = float(np.linalg.norm(t["p"][k] - t["p"][t["parent"][k]], axis=1).sum()); mm = lambda x: float(f"{2e3*float(x):.2g}"); span = float(np.linalg.norm(t["p"].max(0) - t["p"].min(0)))
            meta.append([t["name"], SYSTEMS.index(t["system"]), mats.index(t["material"]), infos.index(t["info"]), 0] + [round(float(x), 3) for x in (t["p"].max(0) + t["p"].min(0))/2] + [round(span, 3), valve(t), [F.runs(t["parent"]), mm(t["r"].max()), mm(t["r"].min()), round(L, 2)]])
        limb_from = first
        groups[gr] = dict(nv=len(q), ni=len(I), lo=lo.tolist(), hi=hi.tolist(), ranges=ranges, tree=tree); blobs += [qb, np.concatenate(ids).astype("<u2").tobytes(), zb, *tb]
    raw = b"".join(blobs); data = base64.b64encode(zlib.compress(raw, 9)).decode(); f = lambda x: float(f"{x:.3g}")
    head = dict(groups=groups, sizes=[len(x) for x in blobs], systems=SYSTEMS, colors=[colors[k] for k in mats], mats=mats, infos=infos, notes=[report["notes"][k] for k in infos], parts=meta, limb_from=limb_from, ang=P.ANG.tolist(), facts=report["facts"], valves=[[v["name"], v["kind"], f(2*v["radius_mm"]), f(v["holds_kPa"]), f(v["needs_kPa"])] for v in log], version=report["version"], **(extra or {}))
    t = (Path(__file__).parent/template).read_text(encoding="utf-8"); Path(path).write_text(t.replace("/*HEAD*/null", json.dumps(head, separators=(",", ":")).replace("</", "<\\/")).replace("/*DATA*/", data), encoding="utf-8"); return len(raw), len(data)


def glb(m, path, rcut=5e-3, colors=NEW_COLORS):
    """V55 exporter plus the branches thicker than rcut as real tubes. Finer ones and the inner tube coats live only in the viewer."""
    E55.COLORS.update(colors); extra = []
    for t in m["forest"].items:
        v, f = F.tubes((t["p"], t["r"], t["parent"]), 4, rcut)
        if len(f): extra.append(dict(name=t["name"], system=t["system"], material=t["material"], group=t["group"], info=t["info"], nested=False, v=v.astype(np.float32), f=f))
    E55.glb(dict(m, parts=[p for p in m["parts"] if layer(p) != 2] + extra), path); return len(extra)


def notes(m, ph, c):
    b = m["b"]; old = E55.notes(m, ph); v = dict(passive=c["valves"]["passive"], active=c["valves"]["active"], gens=c["lung"]["most_generations"], para=f"{c['lung']['parabronchi']:,}", area=f"{round(c['lung']['area_m2'], -2):,.0f}", gut_m=round(m["rep"]["intestine"]["length_m"]))
    return {**old, **{k: [x.format(**v) for x in t] for k, t in NEW_INFO.items()}}


def run(output_dir, log=print):
    """Build everything and write it to output_dir."""
    from heptapod.genesis56 import build56 as B
    out = Path(output_dir); out.mkdir(parents=True, exist_ok=True); return write(B.assemble(log), out, log)


def facts(m, c, real, count):
    """Left column counted on the V55 build."""
    return [["Branches of vessels, nerves, ducts and air tubes", "", 4551, real], ["Valves without muscle", "", 227, c["valves"]["passive"]], ["Valves with muscle", "", 12, c["valves"]["active"]], ["Air tubes per lung", "", 40, round(c["lung"]["parabronchi"]/7)], ["Bones", "", 441, count("bone")]]


KIT = dict(tag="56", version="0.56.0", joined=variant.JOINED, facts=facts, notes=notes, colors=COLORS, info=INFO, template="viewer56.template.html", checks=lambda m, a: ({}, {}), extra=lambda m: None, limits=[])


def write(m, out, log=print, kit=KIT):
    out = Path(out); tag = kit["tag"]; a = B55.audit(m, log, joined_extra=kit["joined"]); mass = B55.mass_budget(m); ph = E55.physiology(m, a, mass); ph["eyes"] = m["rep"]["eyes"]; c = C.run(m); table = c["valves"].pop("valves"); ok = {**E55.verdicts(C.merging(a), ph), **C.verdicts(c)}; b = c["branches"]
    real = F.stats([t for t in m["forest"].items if t["info"] not in THREADS])["branches"]
    count = lambda k: sum((7 if p["group"] == "limb" else 1) for p in m["parts"] if p["system"] == "skeleton" and p["material"] == k)
    own, done = kit["checks"](m, a); ok.update(done)
    report = dict(version=kit["version"], design_mass_kg=B55.DESIGN_MASS, checks=ok, all_passed=all(ok.values()), mass=mass, physiology=ph, audit=a, detail={**c, **own}, valves=table, organs={k: v for k, v in m["rep"].items() if isinstance(v, dict)}, facts=kit["facts"](m, c, real, count), parts=len(m["parts"]), trees=len(m["forest"].items), parts_with_instances=sum(7 if p["group"] == "limb" else 1 for p in list(m["parts"]) + m["forest"].items), triangles=int(sum(len(p["f"]) for p in m["parts"])),
                  limits=["speculative organism: nothing here is measured on a real animal", "static pose: valves are drawn half open and do not move", "real capillaries and air hairs are far too many to draw; their surface is calculated from an assumed tissue structure", "valve walls and rings are sized from the pressure they must hold, so that check proves the sizing, not nature", "fine branches grow by a space-filling rule, so they show a plausible pattern, not a fixed map", "a fine branch may pass through a neighbouring muscle bundle or gland lobule without a carved channel", "the GLB file holds branches wider than 10 mm and the outer coat of each tube; the rest is only in the viewer", "older simulation stages (V45-V51) still use their own geometry", *kit["limits"]])
    report["notes"] = kit["notes"](m, ph, c); (out/f"report{tag}.json").write_text(json.dumps({k: v for k, v in report.items() if k != "notes"}, indent=2, default=lambda x: x.item() if hasattr(x, "item") else str(x)), encoding="utf-8")
    s = viewer(m, report, out/f"viewer{tag}.html", kit["colors"], kit["info"], kit["template"], kit["extra"](m)); n = glb(m, out/f"heptapod{tag}.glb", colors=kit["colors"]); E55.plates(m, out/f"sections{tag}.png"); log(f"wrote {out} (viewer data {s[1]/1e6:.1f} MB, {n} branch trees in the GLB)")
    return report
