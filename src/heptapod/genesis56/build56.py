"""Assemble V56: V55 packing and routing, then bones, tubes, valves and fine branches."""
import time
import numpy as np
from heptapod.genesis55 import build as B55
from heptapod.genesis56 import variant, bones, detail, nerves, legs, plumbing


def assemble(log=print):
    return finish(B55.assemble(log, variant), log)


def finish(m, log=print):
    """Everything that V56 adds to a packed and routed body."""
    t0 = time.time(); B = detail.Body(m, lambda s: log(f"{s} ({len(B.F.items)} trees, {B.F.segments():,} segments) {time.time()-t0:.0f} s"))
    m["bones"] = dict(column_gap_m=bones.column(B.P, m["R"]), ribs=bones.ribs(B.P)); bones.pelvis(B.P, m["R"]); m["bones"].update(bones.limb_bones(B.P)); bones.crown(B.P, m["R"]); B.log("bones done")
    detail.organs(B); detail.hearts(B); detail.lungs(B); detail.wall(B); detail.muscles(B); detail.gut(B); nerves.build(B); legs.build(B); plumbing.build(B)
    slim(B.P); B.log("meshes slimmed"); m.update(parts=B.P, forest=B.F, valves=B.V, body=B); return m


SLIM = {"intake_sac": 4, "exhaust_sac": 4, "ink_reservoir": 4, "hydraulic_bladder": 3}


def slim(parts):
    """Soft bags need few triangles. That budget is better spent on valves and bones."""
    for p in parts:
        k = SLIM.get(p["info"])
        if k and len(p["f"]) > 1500: p["v"], p["f"] = bones.decimate(p["v"].astype(float), p["f"], len(p["f"])//k)
