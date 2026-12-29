"""Dimensions and tissue of the voice organ, the surrounding medium, and the bridge to the C solver. SI units."""
import ctypes
import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
import numpy as np

CONTROLS = ["p_res", "a_feed", "f1", "asym1", "gap1", "f2", "asym2", "gap2", "neck_l", "neck_r", "lip_l", "lip_r", "f_lip", "vol_l", "vol_r", "a_bub", "squeeze", "a_jet"]
DIAG = ["chest_Pa", "fold1_m2", "fold2_m2", "flow1", "flow2", "lipL_m2", "lipR_m2", "resL_Pa", "resR_Pa", "feed", "bubble_gas", "bubble_flow", "mid_Pa", "top_Pa", "outflow", "x1L", "x1R", "x2L", "x2R", "outlet_Pa"]
TISSUE = 1040.                                             # kg/m3

# gas mixtures at the temperature of the body: density, sound speed, viscosity, ambient pressure
MEDIA = {"air": dict(rho=1.14, c=353., mu=1.9e-5, p0=101325.), "dense fog": dict(rho=5.5, c=165., mu=1.6e-5, p0=101325.), "helium mix": dict(rho=.42, c=600., mu=2.1e-5, p0=101325.)}

# V56 anatomy: trachea r 49 mm from z 7.62 to 8.26, folds at 7.86 and 8.05, resonators 17.1 and 10.3 litres, chest 18.8 litres
BASE = dict(fs=96000., gamma_p=0., g=9.81, rho_l=1030., c_l=1480., sig_l=.055, mu_l=.004, v_chest=.0188, v_resL=.0171, v_resR=.0103, l_t1=.24, l_t2=.19, l_t3=.21, r_trachea=.049, l_out=.80, r_out=.0305, l_feed=.10, l_neck=.030,
            L1=.072, d1a=.0130, d1b=.0036, dep1=.0150, L2=.072, d2a=.0048, d2b=.0014, dep2=.0028, z1=.10, z2=.07, lip_w=.075, lip_da=.0110, lip_db=.0035, lip_dep=.0100, lip_z=.10, lip_adh=1500., lip_film=4e-5,
            wall_m=16., wall_b=9000., wall_k=3.0e6, sac_m=40., sac_b=1200., sac_k=1.5e5, s_chest=.12, s_res=.11, noise=.11, re_c=1700., trap_h=.085, jet_h=.0030, jet_len=.020, jet_gain=.30, mic=5., seed=1., contact=3.)
NOZZLES = (.0010, .0016, .0024, .0034, .0048, .0066)
ORDER = ["fs", "rho", "c", "mu", "gamma_p", "g", "rho_l", "c_l", "sig_l", "mu_l", "p0", "v_chest", "v_resL", "v_resR", "l_t1", "l_t2", "l_t3", "r_trachea", "l_out", "r_out", "l_feed", "l_neck", "L1", "d1a", "d1b", "dep1", "L2", "d2a", "d2b", "dep2", "z1", "z2",
         "lip_w", "lip_da", "lip_db", "lip_dep", "lip_z", "lip_adh", "lip_film", "wall_m", "wall_b", "wall_k", "sac_m", "sac_b", "sac_k", "s_chest", "s_res", "noise", "re_c", "nozzle", "trap_h", "jet_h", "jet_len", "jet_gain", "mic", "seed", "contact"]


def params(medium="air", **change):
    p = {**BASE, **MEDIA[medium], **change}; p["nozzle"] = change.get("nozzle", NOZZLES); return p


def fold_stress(f, length):
    """Tension that a fold of this length needs for the pitch f (stretched string)."""
    return TISSUE*(2*length*np.asarray(f))**2


def fold_pitch(stress, length):
    return np.sqrt(np.asarray(stress)/TISSUE)/(2*length)


_LIB = None


def library():
    """Compile the solver once with the C compiler of the system and load it."""
    global _LIB
    if _LIB is None:
        src = Path(__file__).with_name("solver.c"); key = hashlib.sha256(src.read_bytes()).hexdigest()[:16]; out = Path(tempfile.gettempdir())/f"heptapod_voice_{os.getuid() if hasattr(os, 'getuid') else 0}_{key}.so"
        if not out.exists():
            cc = next((c for c in (os.environ.get("CC"), "cc", "gcc", "clang") if c and shutil.which(c)), None)
            if cc is None: raise RuntimeError("the voice solver needs a C compiler (in Termux: pkg install clang)")
            tmp = out.with_suffix(f".{os.getpid()}.tmp"); subprocess.run([cc, "-O3", "-ffast-math", "-fno-finite-math-only", "-fPIC", "-shared", "-o", str(tmp), str(src), "-lm"], check=True); os.replace(tmp, out)
        _LIB = ctypes.CDLL(str(out)); d = ctypes.POINTER(ctypes.c_double); _LIB.run.restype = ctypes.c_long; _LIB.run.argtypes = [d, d, ctypes.c_long, ctypes.c_long, d, d, ctypes.c_long, ctypes.c_int]
    return _LIB


def simulate(ctrl, p, rate=1000, diag_rate=2000):
    """ctrl: rows of CONTROLS at `rate` per second. Returns (channels, diagnostics): outlet L, outlet R, skin, sum in Pa."""
    ctrl = np.ascontiguousarray(ctrl, float); fs = p["fs"]; hop = int(round(fs/rate)); dh = int(round(fs/diag_rate)); n = (len(ctrl)-1)*hop; out = np.zeros((n, 4)); diag = np.zeros((n//dh + 1, len(DIAG)))
    v = np.array([x for k in ORDER for x in (p[k] if k == "nozzle" else (p[k],))], float); d = ctypes.POINTER(ctypes.c_double); f = lambda a: a.ctypes.data_as(d)
    bad = library().run(f(v), f(ctrl), len(ctrl), hop, f(out), f(diag), dh, len(DIAG))
    if bad: raise ArithmeticError(f"voice state blew up at {bad/fs:.3f} s")
    return out, {k: diag[:, i] for i, k in enumerate(DIAG)}


REST = dict(p_res=0., a_feed=3e-4, f1=26., asym1=1., gap1=.006, f2=130., asym2=1., gap2=.005, neck_l=0., neck_r=0., lip_l=.010, lip_r=.010, f_lip=30., vol_l=1., vol_r=1., a_bub=0., squeeze=0., a_jet=0.)


def score(seconds, rate=1000, **tracks):
    """Breakpoints per control: a number, or [(time, value), ...]. Everything else rests."""
    t = np.arange(int(round(seconds*rate)) + 1)/rate; out = np.empty((len(t), len(CONTROLS)))
    for i, k in enumerate(CONTROLS):
        x = tracks.get(k, REST[k]); out[:, i] = np.interp(t, *np.array(x, float).T) if isinstance(x, (list, tuple)) else x
    assert not set(tracks) - set(CONTROLS), set(tracks) - set(CONTROLS); return out

# V59 geometry compatibility. Diameters, masses and gaps from report59.json.
# Plate thickness from the GLB times 1250 kg/m³. The smallest is clamped
# at 2.2 mm, so its original areal density cannot be recovered uniquely.
LISTS = dict(pl_r=(.085,.058,.036), h_m=(.060,.026,.011), pl_mu=(4.2,3.2,2.75))
BASE.setdefault("h_gap",.010)
