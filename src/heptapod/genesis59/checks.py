"""Checks that only V59 needs: does the voice organ fit, and is it the same organ that the sound model plays?"""
import numpy as np
from heptapod.genesis55.core import resample

OWN = {"hammer_head", "hammer_stem", "hammer_plate", "plate_rim", "hammer_frame", "hammer_muscle", "drum_funnel", "bubble_pipe", "bubble_nozzle", "bubble_pool", "bubble", "flute_pipe", "flute_slit", "flute_edge", "wet_lip", "throat_ring"}
IN_SAC = {"drum_funnel", "bubble_pool", "bubble", "bubble_nozzle", "bubble_pipe", "flute_pipe", "flute_slit", "flute_edge"}


def clashes(m, tol=.003):
    """Voice parts whose surface lies more than tol inside an organ or a big vessel where they do not belong."""
    K = m["K"]; out = []; box = [K.bbox(i) for i in range(len(K.O))]; big = [(k, resample(x[0], 200), float(np.max(x[1]))) for k, x in m["R"].items() if isinstance(x, tuple) and np.ndim(x[0]) == 2 and len(x[0]) > 1 and not k.startswith(("hammer", "trachea", "voice outlet"))]
    for p in m["parts"]:
        if p["info"] not in OWN: continue
        v = p["v"][::max(1, len(p["v"])//400)].astype(np.float32)
        for i, o in enumerate(K.O):
            if o["name"].startswith("resonator") and p["info"] in IN_SAC or o["name"] == "voice chest" and p["info"] in ("bubble_pipe", "flute_pipe"): continue
            lo, hi = box[i]
            if np.any(v.max(0) < lo) or np.any(v.min(0) > hi): continue
            f = float(K.field(i, v[:, None], m["extra"]).min())
            if f < -tol: out.append((p["name"], o["name"], round(1e3*f, 1)))
        for k, q, r in big:
            d = float(np.linalg.norm(v[:, None] - q[None], axis=-1).min()) - r
            if d < -tol: out.append((p["name"], k, round(1e3*d, 1)))
    return out


def run(m, a):
    v = dict(m["voice"]); v["clashes"] = clashes(m); by = {p["name"]: p["v"] for p in m["parts"] if p["info"] in OWN}; gap = {}
    for n in ("Deep", "Middle", "High"): h = by[f"{n} hammer head"]; gap[n] = [round(1e3*float(h[:, 0].min() - by[f"{n} drum plate left"][:, 0].max()), 1), round(1e3*float(by[f"{n} drum plate right"][:, 0].min() - h[:, 0].max()), 1)]
    v["free_way_mm"] = gap; w = a["organ_volume"]
    return {"voice": v}, {"every organ is within 10 % of its planned size": abs(w["worst_error"]) < .10, "voice organ has the volumes of the sound model (5 %)": all(abs(x["body"]/x["sound_model"] - 1) < .05 for x in v["volumes_L"].values()), "each hammer has 10 mm of free way to both plates": all(abs(g - 10) < 1.2 for x in gap.values() for g in x),
                          "every drum funnel ends inside an echo sac": all(d["funnel_end_depth_mm"] > 1 for d in v["drums"]), "no voice part cuts into an organ or a big vessel": not v["clashes"]}
