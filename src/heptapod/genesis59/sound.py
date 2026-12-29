"""Short sound clips for the viewer. The physics of voice57 runs with the sac volumes measured in the built body."""
import base64, json, shutil, subprocess, tempfile
from pathlib import Path
import numpy as np
from heptapod.voice57 import organ as V, voices as W
from heptapod.voice57.export import write_wav

CLIPS = {"rumble": "Deep fold rumble", "reed": "Upper fold reed", "gurgle": "Slime gurgle", "hoot": "Flute hoot", "flutter": "Wet lip flutter", "strike": "Single hammer strikes", "rattle": "Hammer rattle", "choir": "Whole organ together"}
CACHE = Path(__file__).with_name("clips59.json")


def volumes(m):
    r = m["rep"]; return dict(v_resL=r["resonator L"]["lumen_L"]/1e3, v_resR=r["resonator R"]["lumen_L"]/1e3, v_chest=r["voice chest"]["lumen_L"]/1e3)


def render(vol, log=print):
    out = {}; items = {c["key"]: c for c in W.catalogue()}
    for k, title in CLIPS.items():
        c = items[k]; c = dict(c, change={**c["change"], **vol}); y, d, p = W.render(c); y = y - y.mean(); n = min(len(y), int(5.5*p["fs"])); y = y[:n]*np.minimum(1, np.minimum(np.arange(n), n - np.arange(n))/(.03*p["fs"]))
        if not np.isfinite(y).all() or np.abs(y).max() < 1e-4: raise RuntimeError(f"{k} makes no sound with these volumes")
        with tempfile.TemporaryDirectory() as t:
            a, b = Path(t)/"a.wav", Path(t)/"a.mp3"; write_wav(a, y, .89/np.abs(y).max()); subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", str(a), "-ac", "1", "-ar", "32000", "-b:a", "48k", str(b)], check=True); out[k] = dict(title=title, seconds=round(n/p["fs"], 1), mp3=base64.b64encode(b.read_bytes()).decode())
    log(f"{len(out)} sound clips rendered with the volumes of this body"); return out


def clips(m, log=print):
    """Render if a C compiler and ffmpeg are there, otherwise use the stored clips."""
    vol = volumes(m)
    if set(CLIPS).issubset({c["key"] for c in W.catalogue()}) and shutil.which("ffmpeg") and (shutil.which("cc") or shutil.which("gcc")):
        return render(vol, log)
    log("complete rendering toolchain or voice catalogue unavailable: using the stored sound clips"); return json.loads(CACHE.read_text(encoding="utf-8"))["clips"]
