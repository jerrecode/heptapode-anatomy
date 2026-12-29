"""Write V59: same exporter as V56, plus the voice organ, its checks and its sounds."""
from pathlib import Path
from heptapod.genesis56 import export as E56
from heptapod.genesis59 import build, checks, sound, variant
from heptapod.genesis59.info import INFO as NEW_INFO, COLORS as NEW_COLORS, SOUND
from heptapod.voice57 import organ as V, voices as W

COLORS = {**E56.COLORS, **NEW_COLORS}
INFO = {**E56.INFO, **NEW_INFO}


def pitch():
    f = {k: [c["score"][:, V.CONTROLS.index(k)] for c in W.catalogue()] for k in ("f1", "f2")}; lo = min(float(x[x > 0].min()) for x in f["f1"] if (x > 0).any()); hi = max(float(x.max()) for x in f["f2"]); return round(lo), round(hi)


def notes(m, ph, c):
    lo, hi = pitch(); r = m["rep"]; v = dict(n0=round(2e3*min(V.NOZZLES)), n1=round(2e3*max(V.NOZZLES)), lo=lo, hi=hi, vl=round(r["resonator L"]["lumen_L"]), vr=round(r["resonator R"]["lumen_L"]))
    return {**E56.notes(m, ph, c), **{k: [x.format(**v) for x in t] for k, t in NEW_INFO.items()}}


def facts(m, c, real, count):
    """Left column measured on the V56 build with the same code."""
    err = max(abs(v["mesh_L"]/v["target_L"] - 1) for v in m["rep"].values() if isinstance(v, dict) and "target_L" in v)
    return [["Hammers with two drum plates each", "", 0, 3], ["Moving voice makers in the body", "", 4, 4 + 6 + 1 + 4 + 3], ["Largest size error of an organ", "%", 49, round(100*err)], ["Length of the gut", "m", 43, round(m["rep"]["intestine"]["length_m"])], ["Voice tubes that cut through an air sac", "", 2, 0], ["Branches of vessels, nerves, ducts and air tubes", "", 450467, real], ["Valves with muscle", "", 180, c["valves"]["active"]]]


KIT = dict(E56.KIT, tag="59", version="0.59.0", joined=variant.JOINED, facts=facts, notes=notes, colors=COLORS, info=INFO, template="../genesis59/viewer59.template.html", checks=checks.run, extra=lambda m: dict(sound=SOUND, clips=sound.clips(m)),
           limits=["the voice organ is an invention: the film sounds were made by sound designers and nobody described such an organ", "in the viewer the hammers swing slower than they would in the body, so that the eye can follow", "sounds are played louder and cut to a few seconds; the simulation runs outside the viewer"])


def run(output_dir, log=print):
    out = Path(output_dir); out.mkdir(parents=True, exist_ok=True); return E56.write(build.assemble(log), out, log, KIT)
