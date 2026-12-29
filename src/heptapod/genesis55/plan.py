"""Body plan and demand-driven sizing of every organ. SI units unless the key says otherwise.

Nothing here is a measurement of a real heptapod. Each number is either a design choice
(marked CHOICE) or follows from published animal scaling laws or textbook physics (SOURCE).
"""
import numpy as np
from heptapod.genesis55.core import pchip, TAU

G = 9.81                      # CHOICE: designed for Earth gravity, twice the 4.9 of earlier stages
RHO_BLOOD = 1060.
N = 7
ANG = -np.pi/2 + np.arange(N) * TAU / N      # limb 0 is the front (-Y); 1-3 and 6-4 mirror across X=0
FOOT_R = 2.67                 # unchanged foot ring of V43-V54
HIP_R, HIP_Z = .82, 2.86      # hip joint centres; widened from .32 to stop the limb roots overlapping
ANKLE_Z = .245
LIMB_R0, LIMB_R1 = .270, .150

# Outer trunk profile (semi-axes at height z). The base is now a real pelvis.
_Z = [2.36, 2.44, 2.62, 2.90, 3.30, 3.80, 4.40, 5.20, 6.00, 7.00, 7.80, 8.40, 8.90, 9.35, 9.75, 9.98, 10.06]
_X = [.30, .55, .90, 1.13, 1.13, .95, .87, .93, 1.07, 1.18, 1.14, .99, .81, .62, .40, .21, .04]
_Y = [.30, .55, .90, 1.12, 1.09, .88, .76, .76, .82, .88, .86, .77, .65, .52, .35, .19, .04]
rx, ry = pchip(_Z, _X), pchip(_Z, _Y)
Z0, Z1 = _Z[0], _Z[-1]

# Body-wall layers, outside to inside (metres of depth).
LAYERS = [("skin", .006), ("dermis", .018), ("fat", .026), ("tunic", .010),
          ("longitudinal muscle", .054), ("circular muscle", .050), ("oblique muscle", .030), ("coelom lining", .004)]
DEPTH = np.cumsum([t for _, t in LAYERS])     # inner boundary of each layer
WALL = float(DEPTH[-1])


def wall_scale(z):
    """Wall thins towards the crown and floor in proportion to local size."""
    return np.clip(np.minimum(rx(z), ry(z)) / .80, .30, 1.)


def trunk_field(p):
    """First-order signed distance to the outer trunk surface; negative inside."""
    x, y, z = np.moveaxis(np.asarray(p), -1, 0); zc = np.clip(z, Z0, Z1); a, b = rx(zc), ry(zc)
    k = np.sqrt((x/a)**2 + (y/b)**2); g = np.sqrt((x/a**2)**2 + (y/b**2)**2)
    f = np.where(g > 1e-6, k * (k - 1) / np.maximum(g, 1e-6), -np.minimum(a, b))
    e = .01; slope = (rx(np.minimum(zc+e, Z1)) + ry(np.minimum(zc+e, Z1)) - rx(np.maximum(zc-e, Z0)) - ry(np.maximum(zc-e, Z0))) / (4*e)
    f = f / np.sqrt(1 + slope**2)
    return np.maximum(f, np.maximum(Z0 - z, z - Z1))


def on_wall(theta, z, depth=0.):
    """Point on the trunk at polar parameter theta, a given depth below the skin."""
    theta, z, depth = np.broadcast_arrays(np.asarray(theta, float), np.asarray(z, float), np.asarray(depth, float))
    a, b = rx(z), ry(z); d = depth
    n = np.stack((np.cos(theta)/a, np.sin(theta)/b), -1); n /= np.linalg.norm(n, axis=-1, keepdims=True)
    return np.stack((a*np.cos(theta) - d*n[..., 0], b*np.sin(theta) - d*n[..., 1], z), -1)


# --- limb ---------------------------------------------------------------------------------
def limb_radius(t):
    return LIMB_R0 + (LIMB_R1 - LIMB_R0) * np.clip(t, 0, 1)**.85


def limb_center(t):
    """Limb axis in the limb plane (x radial, z up): a shallow arch that hugs the thrust line."""
    t = np.asarray(t, float)[..., None]
    a = np.array([HIP_R, 0, HIP_Z]); c = np.array([FOOT_R, 0, ANKLE_Z])
    b = (a + c) / 2 + np.array([.115, 0, .085])
    return (1-t)**2 * a + 2*t*(1-t) * b + t*t * c


def limb_frame(t):
    """Tangent (distal), dorsal normal, lateral binormal."""
    t = np.asarray(t, float); e = 1e-4
    d = limb_center(np.minimum(t+e, 1)) - limb_center(np.maximum(t-e, 0)); d /= np.linalg.norm(d, axis=-1, keepdims=True)
    b = np.broadcast_to(np.array([0., 1., 0.]), d.shape); n = np.cross(d, b)
    n = np.where(n[..., 2:3] < 0, -n, n)
    return d, n, b


def limb_point(t, a, r):
    """Point at axial station t, angle a from dorsal, radius r (metres at scale 1)."""
    t, a, r = np.broadcast_arrays(np.asarray(t, float), a, r)
    d, n, b = limb_frame(t); s = limb_radius(t) / LIMB_R0
    return limb_center(t) + (s*r*np.cos(a))[..., None] * n + (s*r*np.sin(a))[..., None] * b


# --- sizing --------------------------------------------------------------------------------
def budget(M):
    """Whole-animal demand for body mass M (kg) and the organ sizes that meet it."""
    b = {}
    # Metabolism. SOURCE Kleiber: 3.39 W kg^-0.75. CHOICE: aerobic scope 8.
    b["rest_W"] = 3.39 * M**.75; b["max_W"] = 8 * b["rest_W"]; b["field_W"] = 2.5 * b["rest_W"]
    J_PER_L_O2 = 20100.
    b["o2_rest_L_s"] = b["rest_W"] / J_PER_L_O2; b["o2_max_L_s"] = b["max_W"] / J_PER_L_O2
    b["o2_rest_mmol_s"] = b["o2_rest_L_s"] / 22.414 * 1e3
    # Heart. SOURCE allometry: mass .00588 M^.983 kg, rate 241 M^-.25 /min. a-v O2 difference 5 -> 15 mL/dL.
    b["heart_kg"] = .00588 * M**.983; b["hr_rest"] = 241 * M**-.25
    b["co_rest_L_s"] = b["o2_rest_L_s"] / .05; b["co_max_L_s"] = b["o2_max_L_s"] / .15
    b["stroke_L"] = b["co_rest_L_s"] * 60 / b["hr_rest"]
    b["hr_max"] = b["co_max_L_s"] * 60 / (1.15 * b["stroke_L"])
    b["blood_L"] = .066 * M / 1.06
    # Lung. Fick: A = V.tau/(K.dP), K = 4.1e-16 m2/(s Pa), harmonic barrier .7 um, 2.5 kPa mean gradient, 2x reserve.
    b["barrier_m"] = .7e-6; b["lung_area_m2"] = 2 * b["o2_max_L_s"]*1e-3 * b["barrier_m"] / (4.1e-16 * 2500)
    b["lung_SV"] = 1.3e5 * .5     # m2 per m3 parenchyma: half of a bird's exchange-tissue density over the whole lung
    b["lung_L"] = max(b["lung_area_m2"] / b["lung_SV"], .0296 * M**.94 * .72 * 1e-3) * 1e3   # bird lung volume law sets the floor
    b["air_max_L_s"] = b["o2_max_L_s"] / (.21 * .30)
    # Digestion. Field rate, 5 MJ/kg wet animal food, 80 % assimilated; one day of residence.
    b["food_kg_day"] = b["field_W"] * 86400 / (5e6 * .8)
    b["stomach_L"] = .33 * b["food_kg_day"]; b["crop_L"] = .16 * b["food_kg_day"]
    b["intestine_L"] = .50 * b["food_kg_day"]; b["colon_L"] = .22 * b["food_kg_day"]
    b["liver_kg"] = .033 * M**.87
    # Excretion. SOURCE kidney .00732 M^.846 kg, urine .0789 M^.75 L/day, 6 h of storage.
    b["kidney_kg"] = .00732 * M**.846; b["urine_L_day"] = .0789 * M**.75; b["bladder_L"] = b["urine_L_day"] / 4
    b["brain_kg"] = 43.           # CHOICE: retained from the V5-V54 core; 2.7 g/kg, a very large brain
    b["brain_W"] = 11 * b["brain_kg"]
    b["spleen_kg"] = .0025 * M
    b["skeleton_kg"] = .061 * M**1.09 * .60    # mammal law x .6: no long bones in bending, partly hydrostatic trunk
    b["muscle_kg"] = .45 * M
    return b


def mean_arterial_pressure():
    """Heart must lift blood to the crown and still leave 13.3 kPa (100 mmHg) there."""
    heart, top = 6.90, 9.28
    return RHO_BLOOD * G * (top - heart) + 13.3e3


def shell(P, r_in, stress):
    """Outer radius of a thick sphere whose mean wall stress is `stress` at pressure P (Laplace)."""
    return r_in * np.sqrt(1 + P / stress)


def sizes(M):
    """Budget plus the packing targets derived from it."""
    b = budget(M); ball = lambda v: (3 * v / (4*np.pi))**(1/3)
    b["map_Pa"] = mean_arterial_pressure(); b["pap_Pa"] = 3.3e3
    edv = 1.75 * b["stroke_L"] * 1e-3                       # 57 % ejection fraction at rest
    # Mid-ejection cavity, 25 kPa systolic wall stress; wall volume is conserved through the beat.
    ri = ball(.75 * edv)
    b["lv_wall_m3"] = 4/3*np.pi*(shell(b["map_Pa"], ri, 25e3)**3 - ri**3)
    b["rv_wall_m3"] = max(4/3*np.pi*(shell(b["pap_Pa"], ri, 12e3)**3 - ri**3), .012)
    b["edv_m3"] = edv; b["lv_outer"] = edv + b["lv_wall_m3"]; b["rv_outer"] = edv + b["rv_wall_m3"]
    b["atrium_m3"] = .8 * edv; b["at_outer"] = b["atrium_m3"] * 1.22
    # Vessels: 1.25 m/s mean in the aorta at maximum output, Murray's cube law below it.
    q = b["co_max_L_s"] * 1e-3; ra = np.sqrt(q / 1.25 / np.pi); b["r_aorta_lumen"] = float(ra)
    b["murray"] = q / ra**3
    lum = lambda frac: ra * frac**(1/3)
    wall_a = lambda r: r + b["map_Pa"] * r / 1.5e5          # Laplace, 150 kPa working stress
    b["lumen"] = lum; b["wall_a"] = wall_a
    b["r"] = dict(aorta=float(wall_a(lum(.85))), cava=float(1.25*lum(.75)), cava_up=float(1.2*lum(.18)),
                  carotid=float(wall_a(lum(.10))), ring_a=float(wall_a(lum(.33))), ring_v=float(1.2*lum(.33)))
    # Air sacs: 18 % of body volume, inside the 10-20 % (lungs plus sacs) reported for birds.
    gas = .165 * (M / 900.); b["gas_m3"] = gas
    b["sac_in"] = gas * .53 / 7; b["sac_out"] = gas * .47 / 7
    # Gut tubes: radius is a design choice, length follows from volume, region from packing pitch.
    b["r_int"], b["r_int_out"], b["pitch_int"] = .032, .039, .084
    b["r_col"], b["r_col_out"] = .074, .084
    b["L_int"] = b["intestine_L"]*1e-3 / (np.pi * b["r_int"]**2); b["L_col"] = b["colon_L"]*1e-3 / (np.pi * b["r_col"]**2)
    b["intestine_region"] = b["L_int"] * b["pitch_int"]**2 * 2.08
    b["fat_body"] = .035 * M / 920
    return b
