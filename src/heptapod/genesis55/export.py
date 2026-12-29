"""Reports and files: GLB, single-file 3D viewer, cross-section plates, JSON report."""
import base64
import json
import struct
import zlib
from pathlib import Path
import itertools
import numpy as np
from heptapod.genesis55 import plan as P, organs as O, trunk as T, checks as C
from heptapod.genesis55.core import merge, rotz, volume, area, length, grid, TubeMap
from heptapod.genesis55.info import INFO

SYSTEMS = ["skin", "wall muscle", "deep muscle", "limb muscle", "skeleton", "digestive", "respiratory", "heart", "arterial", "venous", "nervous", "sensory", "vocal", "excretory", "reproductive", "endocrine", "immune", "hydraulic", "ink", "store"]
COLORS = {"skin": "8f8a86", "fat": "ecc87e", "fascia": "ddd5c6", "tendon": "efe8d6", "muscle": "b04a4c", "muscle light": "c4625f", "muscle dark": "963b41", "cardiac muscle": "9a2632", "bone": "efe3c6", "marrow": "a3524a", "cartilage": "a9cfd3", "tooth": "f7f0df", "elastin": "dcc391",
          "digestive wall": "d39c78", "mucosa": "dc8f86", "gut pale": "dba68b", "colon": "b98263", "digestive contents": "7d7a4a", "gland": "dd9a5f", "liver": "7d3230", "bile": "8a9440", "exchange tissue": "e3a3a8", "elastic membrane": "bcd9e2", "airway wall": "8fbccb", "gas": "dff0f5",
          "arterial wall": "d1323b", "venous wall": "4468b3", "oxygenated blood": "e0454b", "deoxygenated blood": "5a3f78", "nerve": "eccb4e", "ganglion": "f2a93b", "brain": "eacb86", "retina": "d97a3f", "pigment": "3a2e33", "lens": "d5eef4", "membrane": "e6c4cf", "sensory fluid": "86c5d8",
          "vocal membrane": "c3a3df", "valve": "f0b9bd", "excretory": "b06a55", "excretory pale": "e6cf8a", "urine": "e8d774", "reproductive": "cf86a8", "immune": "93b57c", "lymph": "b7d39b", "hydraulic wall": "3fa9a0", "hydraulic fluid": "7fd0c8", "ink wall": "705a86", "ink": "2f2440"}


def physiology(m, audit, mass):
    b, R, rep = m["b"], m["R"], m["rep"]; M = mass["total_kg"]; out = {}; com = mass["com_m"]
    lung = sum(rep[f"lung {j+1}"]["mesh_L"] for j in range(7)); A = lung*1e-3*b["lung_SV"]
    out["demand"] = {k: float(b[k]) for k in ("rest_W", "max_W", "o2_rest_mmol_s", "co_rest_L_s", "co_max_L_s", "hr_rest", "hr_max", "stroke_L", "blood_L", "food_kg_day", "urine_L_day", "air_max_L_s")}
    need = b["lung_area_m2"]/2; out["lung"] = dict(area_m2=A, needed_at_max_m2=need, reserve=A/need)
    st = {}
    for n in (7, 6, 5, 4):
        ok = [(C.stance(M, s, com[:2], dyn=1. if n == 7 else 1.15), s) for s in itertools.combinations(range(7), n)]; ok = [(f.max(), s) for f, s in ok if f.min() > 0]; w, s = min(ok)
        st[str(n)] = dict(limbs=[i+1 for i in s], worst_foot_kN=float(w/1e3), **{k: round(v, 3) for k, v in C.limb_statics(w, .55).items()})
    out["standing"] = st; lm = mass["by_system_kg"]["limbs"]/7; out["swing"] = C.swing(R, lm*.70, lm*.30)
    # tipping: horizontal distance from the centre of mass to the edge of the five-foot support polygon
    a = P.ANG[[i-1 for i in st["5"]["limbs"]]]; v = P.FOOT_R*np.stack((np.cos(a), np.sin(a)), 1); v = v[np.argsort(np.arctan2(v[:, 1], v[:, 0]))]; e = np.roll(v, -1, 0) - v; r = np.array(com[:2]) - v; d = (e[:, 0]*r[:, 1] - e[:, 1]*r[:, 0])/np.linalg.norm(e, axis=1)
    out["stability"] = dict(margin_five_feet_m=float(d.min()), tilt_limit_deg=float(np.degrees(np.arctan2(d.min(), com[2]))))
    q, r0, _ = R["aorta"]; c, rc, _ = R["carotid"]; la = P.limb_center(np.linspace(0, 1, 60)); fr = P.limb_radius(np.linspace(0, 1, 60))/P.LIMB_R0
    out["circulation"] = C.circulation(b, dict(aorta=(q, np.asarray(r0)*.80), carotid=(c, rc*.80), limb=(la, .0255*.62*fr)))
    lv = rep["left ventricle"]; ri = (3*.75*lv["lumen_L"]*1e-3/(4*np.pi))**(1/3); ro = (3*(lv["mesh_L"]*1e-3 - .25*lv["lumen_L"]*1e-3)/(4*np.pi))**(1/3); out["left_ventricle"] = dict(cavity_L=lv["lumen_L"], muscle_kg=(lv["mesh_L"]-lv["lumen_L"])*1.055, wall_stress_kPa=float(b["map_Pa"]*ri*ri/(ro*ro-ri*ri)/1e3))
    out["airway"] = C.airway(b); cord = length(R["radial nerve0"][0]) + length(R["limb nerve root0"][0]) + 3.2 + .7; out["nerve"] = C.nerve(cord)
    sk = [p for p in m["parts"] if p["name"] in ("Skin of the trunk",)] ; Aout = sum(area(p["v"].astype(float), p["f"]) for p in sk) + 7*sum(area(p["v"].astype(float), p["f"])*.5 for p in m["parts"] if p["name"] in ("Skin of the limb", "Skin of the foot")) + 7*sum(area(p["v"].astype(float), p["f"]) for p in m["parts"] if p["info"] == "digit_skin")
    out["heat"] = C.heat(b, Aout); out["vision"] = C.vision()
    gut = rep["intestine"]["lumen_L"] + rep["colon"]["lumen_L"] + rep["stomach"]["lumen_L"] + rep["crop"]["lumen_L"]; out["gut"] = dict(capacity_L=gut, daily_food_L=b["food_kg_day"]/1.04, residence_h=24*gut/(b["food_kg_day"]/1.04))
    out["gas"] = dict(volume_L=mass["gas_in_sacs_L"], share_of_body=mass["gas_in_sacs_L"]*1e-3/(mass["trunk_volume_m3"] + 7*mass["limb_volume_each_m3"]), body_density=M/(mass["trunk_volume_m3"] + 7*mass["limb_volume_each_m3"]))
    return out


def verdicts(a, ph):
    """Named pass/fail list used by the tests and the viewer."""
    s5 = ph["standing"]["5"]
    return {
        "no point belongs to two organs": a["exclusive_space"]["in_two_organs"] == 0 and a["exclusive_space"]["organ_and_fixed_part"] == 0 and a["exclusive_space"]["organ_and_vessel"] == 0,
        "at most three vessel touches, none deeper than 15 mm": a["vessel_vessel"]["pairs_overlapping"] + a["vessel_fixed"]["pairs_overlapping"] <= 3 and all(x[2] > -.015 for x in a["vessel_vessel"]["list"] + a["vessel_fixed"]["list"]),
        "hip and column parts do not collide": a["fixed_fixed"]["pairs_overlapping"] == 0,
        "limb roots are apart": a["limb_root_clearance_m"] > .10, "limb cross-section has no overlap": a["limb_section_clearance_m"] > 0,
        "median organ volume error below 6 %": a["organ_volume"]["median_abs_error"] < .06,
        "lungs cover full effort": ph["lung"]["reserve"] > 1, "gut holds a day of food": ph["gut"]["residence_h"] > 20,
        "brain perfusion above 10 kPa": ph["circulation"]["crown_kPa"] > 10, "legs still perfused at full effort": ph["circulation"]["leg_driving_pressure_at_max_kPa"] > 13, "heart wall stress below 30 kPa": ph["left_ventricle"]["wall_stress_kPa"] < 30,
        "walking on five feet: cartilage below 6 MPa": s5["joint_MPa"] < 6, "walking on five feet: bone below 50 MPa": s5["bone_MPa"] < 50, "walking on five feet: ligament below 40 MPa": s5["stay_MPa"] < 40,
        "leg can be lifted": ph["swing"]["margin"] > 1, "stable on five feet": ph["stability"]["margin_five_feet_m"] > .3, "retina in focus": max(e["focal_error_m"] for e in ph["eyes"]) < 1e-3, "eyes at the surface": max(e["depth_of_front_m"] for e in ph["eyes"]) < .005}


def notes(m, ph):
    b, rep = m["b"], m["rep"]; f = dict(swing_need=round(ph["swing"]["needed_Nm"], -1), swing_have=round(ph["swing"]["levator_fan_Nm"], -1), food=round(b["food_kg_day"]), gut=round(rep["intestine"]["length_m"]), liver=round((rep["liver R"]["mesh_L"]+rep["liver L"]["mesh_L"])*1.06),
        kidney=round(b["kidney_kg"]/2), map=round(b["map_Pa"]/133.3), lungarea=f"{round(ph['lung']['area_m2'], -2):,.0f}", gas=f"{round(ph['gas']['volume_L'], -1):,.0f}", brain=round(b["brain_kg"]), joint=round(ph["standing"]["5"]["joint_MPa"], 1), stay=round(ph["standing"]["5"]["stay_MPa"]), footp=round(P.RHO_BLOOD*P.G*6.75/133.3), ms=round(ph["nerve"]["brain_to_foot_ms"]), loop=round(ph["nerve"]["local_loop_ms"]))
    f = {k: (f"{v:,.0f}" if isinstance(v, float) and v > 100 else v) for k, v in f.items()}
    return {k: [x.format(**f) for x in v] for k, v in INFO.items()}


def label_volume(m, h=.04):
    """Coarse tissue map of the trunk for the slice plates: index into SYSTEMS + 2 (0 outside, 1 connective)."""
    g, lo, n = grid([-1.4, -1.4, 2.28], [1.4, 1.4, 10.12], h); lab = np.zeros(g.shape[:3], np.uint8); f = T.outer_skin(g); lab[f < 0] = 1; dep = -P.trunk_field(g); s = P.wall_scale(np.clip(g[..., 2], P.Z0, P.Z1)); z = g[..., 2]; K = m["K"]
    lab[(f < 0) & (f > -.05)] = 2; w = (z > 3.95) & (dep > P.DEPTH[3]*s) & (dep < P.DEPTH[6]*s); lab[w] = 2 + SYSTEMS.index("wall muscle")
    fl = np.stack([O.raw_field(o, g) - w for o, w in zip(K.O, K.w)]).astype(np.float32); i = fl.argmin(0); ok = (fl.min(0) < 0) & (O.coelom_field(g) < 0); si = np.array([SYSTEMS.index(o["system"]) + 2 for o in K.O], np.uint8); lab[ok] = si[i[ok]]
    return lab, lo, h


def plates(m, path):
    """Three printed cross-sections of the packed trunk."""
    from PIL import Image, ImageDraw
    K = m["K"]; h = .008; ims = []; mus = TubeMap([(v[0], v[1]) for v in m["R"].values() if isinstance(v, tuple) and v[2] == "muscle"], *O.DOMAIN)
    pal = np.array([[int(COLORS.get(o["material"], "cccccc")[i:i+2], 16) for i in (0, 2, 4)] for o in K.O])
    for ax, at in ((1, 0.), (0, .0), (2, 6.85), (2, 5.45), (2, 4.45), (2, 3.32)):
        lo, hi = np.array([-1.3, -1.3, 2.3]), np.array([1.3, 1.3, 10.1]); u, v = [a for a in range(3) if a != ax]; U = np.arange(lo[u], hi[u], h); V = np.arange(lo[v], hi[v], h)[::-1]; p = np.zeros((len(V), len(U), 3), np.float32); p[..., ax] = at; p[..., u] = U[None]; p[..., v] = V[:, None]
        im = np.full(p.shape, 255, np.uint8); f = T.outer_skin(p); im[f < 0] = (232, 214, 190); dep = -P.trunk_field(p); s = P.wall_scale(np.clip(p[..., 2], P.Z0, P.Z1)); pr = 0
        for k, D in enumerate(P.DEPTH):
            q = (dep > pr*s) & (dep <= D*s) & (p[..., 2] > (3.95 if k > 3 else 0)); im[q] = [(110, 104, 100), (176, 150, 135), (240, 208, 140), (244, 238, 224), (176, 74, 76), (150, 59, 65), (196, 98, 95), (225, 205, 190)][k]; pr = D
        g = np.stack([O.raw_field(o, p) - w for o, w in zip(K.O, K.w)]); i = g.argmin(0); a = np.sort(g, 0); fx = np.minimum(O.fixed_field(m["R"], p), 9); ex = m["vessel_map"](p); q = (a[0] < 0) & (a[0] < a[1] - O.GAP) & (O.coelom_field(p) < -.004) & (fx > O.GAP) & (ex > O.GAP); im[q] = pal[i[q]]
        im[fx < 0] = (250, 244, 228); im[mus(p) < 0] = (176, 74, 76); im[ex < 0] = (200, 60, 66); ims.append(Image.fromarray(im))
    W = ims[0].width + ims[1].width + 2*ims[2].width + 60; H = max(ims[0].height, 2*ims[2].height + 20); w = Image.new("RGB", (W, H), "white"); w.paste(ims[0], (0, 0)); w.paste(ims[1], (ims[0].width + 20, 0)); x = ims[0].width + ims[1].width + 40
    for k, im in enumerate(ims[2:]): w.paste(im, (x + (k % 2)*(im.width + 20), (k//2)*(im.height + 20)))
    w.save(path)


def glb(m, path):
    """One node per system and tissue; limbs are baked seven times so every viewer shows them."""
    H = lambda s: [round((int(s[i:i+2], 16)/255)**2.2, 4) for i in (0, 2, 4)]; g = {}
    for p in m["parts"]: g.setdefault((p["system"], p["material"], p["group"]), []).append((p["v"].astype(float), p["f"]))
    buf = bytearray(); bv, ac, me, no, ma = [], [], [], [], []
    def put(b, t): bv.append(dict(buffer=0, byteOffset=len(buf), byteLength=len(b), target=t)); buf.extend(b + b"\0"*(-len(b) % 4)); return len(bv) - 1
    for (s, mat, gr), ms in sorted(g.items()):
        v, f = merge(ms); q = np.stack((v[:, 0], v[:, 2], -v[:, 1]), 1).astype("<f4"); n = np.zeros_like(q); fn = np.cross(q[f[:, 1]]-q[f[:, 0]], q[f[:, 2]]-q[f[:, 0]])
        for k in range(3): np.add.at(n, f[:, k], fn)
        n = (n/np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12)).astype("<f4"); a = len(ac)
        ac += [dict(bufferView=put(q.tobytes(), 34962), componentType=5126, count=len(q), type="VEC3", min=q.min(0).tolist(), max=q.max(0).tolist()), dict(bufferView=put(n.tobytes(), 34962), componentType=5126, count=len(q), type="VEC3"), dict(bufferView=put(f.astype("<u4").tobytes(), 34963), componentType=5125, count=int(f.size), type="SCALAR")]
        ma.append(dict(name=mat, doubleSided=True, pbrMetallicRoughness=dict(baseColorFactor=H(COLORS[mat]) + [1], metallicFactor=0, roughnessFactor=.55))); me.append(dict(name=f"{s} / {mat}", primitives=[dict(attributes=dict(POSITION=a, NORMAL=a+1), indices=a+2, material=len(ma)-1)]))
        for j in range(7 if gr == "limb" else 1):
            nd = dict(mesh=len(me)-1, name=f"{s} / {mat}" + (f" / limb {j+1}" if gr == "limb" else ""))
            if gr == "limb": nd["rotation"] = [0, float(np.sin(P.ANG[j]/2)), 0, float(np.cos(P.ANG[j]/2))]
            no.append(nd)
    j = json.dumps(dict(asset=dict(version="2.0", generator="Heptapod Genesis V55"), scene=0, scenes=[dict(nodes=list(range(len(no))))], nodes=no, meshes=me, materials=ma, accessors=ac, bufferViews=bv, buffers=[dict(byteLength=len(buf))])).encode(); j += b" "*(-len(j) % 4)
    Path(path).write_bytes(struct.pack("<III", 0x46546C67, 2, 28 + len(j) + len(buf)) + struct.pack("<II", len(j), 0x4E4F534A) + j + struct.pack("<II", len(buf), 0x004E4942) + bytes(buf))


def viewer(m, report, path):
    """Self-contained HTML. Geometry is quantised to 16 bits, delta coded and deflated."""
    order = sorted(range(len(m["parts"])), key=lambda i: (m["parts"][i]["group"], SYSTEMS.index(m["parts"][i]["system"]), m["parts"][i]["info"].startswith(("digit_", "touch")) and m["parts"][i]["info"] != "digit_skin")); mats = sorted(COLORS); infos = sorted(INFO); meta = []; blobs = []; groups = {}
    for gr in ("body", "limb"):
        ps = [m["parts"][i] for i in order if m["parts"][i]["group"] == gr]; V = np.vstack([p["v"] for p in ps]); lo, hi = V.min(0), V.max(0); q = np.round((V - lo)/(hi - lo)*65535).astype(np.int32); idx = []; off = 0; ranges = []; at = 0; ids = []
        for p in ps:
            pid = len(meta); v = volume(p["v"].astype(float), p["f"]); meta.append([p["name"], SYSTEMS.index(p["system"]), mats.index(p["material"]), infos.index(p["info"]), round(abs(v)*1e3, 3 if v < .001 else 1)] + [round(float(x), 2) for x in p["v"].mean(0)])
            idx.append(p["f"].ravel() + off); off += len(p["v"]); ids.append(np.full(len(p["v"]), pid, np.uint16)); fine = p["info"].startswith(("digit_", "touch")) and p["info"] != "digit_skin"; key = (SYSTEMS.index(p["system"]), int(fine))
            if ranges and ranges[-1][0] == list(key): ranges[-1][2] += p["f"].size
            else: ranges.append([list(key), at, int(p["f"].size)])
            at += p["f"].size
        I = np.concatenate(idx).astype(np.int64); d = np.diff(np.r_[0, I]); z = np.where(d >= 0, 2*d, -2*d-1).astype("<u4"); zb = z.view(np.uint8).reshape(-1, 4).T.tobytes(); dq = np.diff(np.vstack((np.zeros((1, 3), np.int32), q)), axis=0).astype(np.int16).view(np.uint16); qb = dq.T.astype("<u2").reshape(-1).view(np.uint8).reshape(-1, 2).T.tobytes()
        groups[gr] = dict(nv=len(q), ni=len(I), lo=lo.tolist(), hi=hi.tolist(), ranges=[[*k, a, n] for k, a, n in ranges]); blobs += [qb, np.concatenate(ids).astype("<u2").tobytes(), zb]
    raw = b"".join(blobs); data = base64.b64encode(zlib.compress(raw, 9)).decode(); head = dict(groups=groups, sizes=[len(x) for x in blobs], systems=SYSTEMS, colors=[COLORS[k] for k in mats], mats=mats, infos=infos, notes=[report["notes"][k] for k in infos], parts=meta, ang=P.ANG.tolist(), facts=report["facts"], version="0.55.0")
    t = (Path(__file__).with_name("viewer55.template.html")).read_text(encoding="utf-8"); Path(path).write_text(t.replace("/*HEAD*/null", json.dumps(head, separators=(",", ":")).replace("</", "<\\/")).replace("/*DATA*/", data), encoding="utf-8"); return len(raw), len(data)


def run(output_dir, log=print):
    """Build everything and write it to output_dir."""
    from heptapod.genesis55 import build as B
    out = Path(output_dir); out.mkdir(parents=True, exist_ok=True); m = B.assemble(log); a = B.audit(m, log); mass = B.mass_budget(m); ph = physiology(m, a, mass); ph["eyes"] = m["rep"]["eyes"]; ok = verdicts(a, ph); L = lambda x: float(x)
    facts = [["Lung surface (V55 assumes fine tissue)", "m²", .96, round(ph["lung"]["area_m2"])], ["Blood", "litres", 16, round(m["b"]["blood_L"])], ["Oxygen uptake at rest", "mmol/s", .58, round(m["b"]["o2_rest_mmol_s"], 1)], ["Small intestine", "m", 2.7, round(m["rep"]["intestine"]["length_m"])],
             ["Empty filler inside the trunk", "%", 86, round(100*(1 - a["exclusive_space"]["filled_fraction"]))], ["Gap between leg roots", "cm", -53, round(100*a["limb_root_clearance_m"])], ["Eyes below the skin", "cm", 23, 0]]
    report = dict(version="0.55.0", design_mass_kg=B.DESIGN_MASS, checks=ok, all_passed=all(ok.values()), mass=mass, physiology=ph, audit=a, organs={k: v for k, v in m["rep"].items() if isinstance(v, dict)}, facts=facts, parts=len(m["parts"]), parts_with_instances=sum(7 if p["group"] == "limb" else 1 for p in m["parts"]), triangles=int(sum(len(p["f"]) for p in m["parts"])),
                  limits=["speculative organism: nothing here is measured on a real animal", "static pose; no whole-body dynamics or tissue deformation", "lung, kidney and capillary microstructure is assumed, not drawn", "branches below about 3 mm are left out", "small vessels cross muscle layers without a carved channel", "older simulation stages (V45-V51) still use their own geometry"])
    report["notes"] = notes(m, ph); (out/"report55.json").write_text(json.dumps({k: v for k, v in report.items() if k != "notes"}, indent=2, default=lambda x: x.item() if hasattr(x, "item") else str(x)), encoding="utf-8")
    glb(m, out/"heptapod55.glb"); s = viewer(m, report, out/"viewer55.html"); plates(m, out/"sections55.png"); log(f"wrote {out} (viewer data {s[1]/1e6:.1f} MB)")
    return report
