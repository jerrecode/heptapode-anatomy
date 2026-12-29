"""Assemble V59: the V56 body with the voice organ inside."""
import time
from heptapod.genesis55 import build as B55
from heptapod.genesis56 import bones, build56, detail, nerves, legs, plumbing
from heptapod.genesis59 import variant, voice


def assemble(log=print):
    return finish(B55.assemble(log, variant), log)


def finish(m, log=print):
    t0 = time.time(); voice.folds(m); B = detail.Body(m, lambda s: log(f"{s} ({len(B.F.items)} trees, {B.F.segments():,} segments) {time.time()-t0:.0f} s"))
    m["bones"] = dict(column_gap_m=bones.column(B.P, m["R"]), ribs=bones.ribs(B.P)); bones.pelvis(B.P, m["R"]); m["bones"].update(bones.limb_bones(B.P)); bones.crown(B.P, m["R"]); B.log("bones done")
    detail.organs(B); detail.hearts(B); detail.lungs(B); detail.wall(B); detail.muscles(B); detail.gut(B); nerves.build(B); legs.build(B); plumbing.build(B); voice.build(B)
    build56.slim(B.P); B.log("meshes slimmed"); m.update(parts=B.P, forest=B.F, valves=B.V, body=B); return m
