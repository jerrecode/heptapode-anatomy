"""Physics and physiology checks that use the built geometry, not the design targets. SI."""
import numpy as np
from heptapod.genesis55 import plan as P
from heptapod.genesis55.limb import CONDUITS, SECTORS, BONE, MARROW, scale
from heptapod.genesis55.core import TAU, length

MU_BLOOD, MU_AIR = 3.5e-3, 1.85e-5


def stance(mass, supports, com, g=P.G, dyn=1.):
    """Least-squares vertical foot loads for a set of supporting limbs."""
    a = P.ANG[list(supports)]; xy = P.FOOT_R * np.stack((np.cos(a), np.sin(a)), 1); W = mass*g*dyn
    A = np.vstack((np.ones(len(a)), xy.T)); return np.linalg.lstsq(A, W*np.array([1, com[0], com[1]]), rcond=None)[0]


def limb_statics(load, friction=.50):
    """Section forces along the limb for a foot load, thrust angle set by usable friction.

    The body weight wants to splay the limb. Passive inner stays carry the moment, as in the
    stay apparatus of standing horses; the ossicle chain takes thrust plus stay tension.
    """
    t = np.linspace(.03, .98, 96); c = P.limb_center(t); d, n, _ = P.limb_frame(t); s = scale(t)
    foot = np.array([P.FOOT_R + friction*P.ANKLE_Z, 0, 0.])      # pressure centre shifts outward under the collar, so the ankle carries no moment
    F = load*np.array([-friction, 0, 1.])
    r = foot - c; M = r[:, 2]*F[0] - r[:, 0]*F[2]          # sagittal moment about each joint
    axial = np.abs(d @ F)
    lever = CONDUITS["inner stay 1"][1]*np.cos(np.deg2rad(180 - CONDUITS["inner stay 1"][0]))*s
    lever2 = CONDUITS["outer stay 1"][1]*s
    T = np.where(M < 0, -M/lever, M/lever2)
    A = np.where(M < 0, 2*np.pi*(CONDUITS["inner stay 1"][2]*s)**2, 2*np.pi*(CONDUITS["outer stay 1"][2]*s)**2)
    bone = np.pi*(BONE**2*.74**2 - MARROW**2*.8)*s*s; joint = np.pi*(BONE*.97*s)**2; N = axial + T
    return dict(stay_MPa=float((T/A).max()/1e6), bone_MPa=float((N/bone).max()/1e6), joint_MPa=float((N/joint).max()/1e6), hip_moment_kNm=float(-M[0]/1e3))


def swing(R, limb_mass, foot_mass, g=P.G):
    """Can the levator fan lift a free, straight limb? Moment arms are measured on the built paths."""
    t = np.linspace(0, 1, 200); c = P.limb_center(t); w = P.limb_radius(t)**2; x = np.sum((c[:, 0] - P.HIP_R)*w)/w.sum()
    need = g*(limb_mass*x + foot_mass*(P.FOOT_R - P.HIP_R)); a = P.ANG[0]; hip = np.array([P.HIP_R*np.cos(a), P.HIP_R*np.sin(a), P.HIP_Z]); axis = np.array([-np.sin(a), np.cos(a), 0])
    M = 0.; arms = []
    for k in range(4):
        q, r, _ = R[f"hip levator0.{k}"]; i = int(.62*len(q)); u = q[i] - q[i+3]; u = u/np.linalg.norm(u)
        arm = abs(np.cross(q[i] - hip, u) @ axis); arms.append(arm); M += np.pi*np.max(r)**2*250e3*arm
    return dict(needed_Nm=float(need), levator_fan_Nm=float(M), mean_arm_m=float(np.mean(arms)), margin=float(M/need))


def buckling(E=1.2e10):
    """Euler load of the ossicle column between two stay-braced joints and as a whole with stays."""
    I = np.pi/4*((BONE*.74*.55)**4 - (MARROW*.55)**4); L = 3.22/24
    return float(np.pi**2*E*I/L**2)


def circulation(b, seg):
    """Legs hold under a third of the muscle, so they get 40 % of maximum output. Arterial drop from the aortic root to the crown and to the front foot, at rest and flat out."""
    def drop(path, r, q):
        p = np.asarray(path); L = np.linalg.norm(np.diff(p, axis=0), axis=1); r = np.broadcast_to(r, (len(p),)); r = (r[1:]+r[:-1])/2
        re = 2*P.RHO_BLOOD*q/(np.pi*r*MU_BLOOD); f = np.where(re < 2300, 64/np.maximum(re, 1), .316/np.maximum(re, 1)**.25)
        return float(np.sum(f*L/(2*r)*.5*P.RHO_BLOOD*(q/(np.pi*r*r))**2))
    out = {}
    for nm, q in (("rest", b["co_rest_L_s"]*1e-3), ("max", b["co_max_L_s"]*1e-3)):
        head = drop(*seg["carotid"], q*(.10 if nm == "rest" else .04)); leg = drop(*seg["aorta"], q*.8) + drop(*seg["limb"], q/7*(.25 if nm == "rest" else .40))
        out[nm] = dict(friction_to_crown_kPa=head/1e3, friction_to_foot_kPa=leg/1e3)
    out["mean_pressure_kPa"] = b["map_Pa"]/1e3; out["crown_kPa"] = (b["map_Pa"] - P.RHO_BLOOD*P.G*(9.28-6.9))/1e3 - out["rest"]["friction_to_crown_kPa"]
    out["leg_driving_pressure_at_max_kPa"] = b["map_Pa"]/1e3 - out["max"]["friction_to_foot_kPa"] - 2.1
    out["foot_artery_kPa"] = (b["map_Pa"] + P.RHO_BLOOD*P.G*(6.9-.15))/1e3; out["foot_vein_no_valves_kPa"] = P.RHO_BLOOD*P.G*(3.1-.15)/1e3
    out["foot_vein_with_valves_kPa"] = P.RHO_BLOOD*P.G*.20/1e3
    return out


def airway(b, r=.022, L=.34):
    q = b["air_max_L_s"]*1e-3/7*2                         # each unit inhales half of the time
    v = q/(np.pi*r*r); re = 1.14*v*2*r/MU_AIR; f = .316/re**.25
    return dict(peak_speed_m_s=float(v), drop_kPa=float((f*L/(2*r)+1.5)*.5*1.14*v*v/1e3))


def nerve(path_m, v=70.):
    return dict(brain_to_foot_ms=float(1e3*path_m/v), local_loop_ms=float(1e3*2*3.2/v + 15), fall_time_ms=float(1e3*np.sqrt(2*2.4/P.G)))


def heat(b, area_m2):
    return dict(area_m2=float(area_m2), rest_W_m2=float(b["rest_W"]/area_m2), max_W_m2=float(.8*b["max_W"]/area_m2))


def vision(rl=.026, photoreceptor=3e-6):
    f = 2.55*rl; return dict(focal_mm=f*1e3, cycles_per_degree=float(f*np.deg2rad(1)/(2*photoreceptor)), diffraction_cpd=float(np.deg2rad(1)*2*rl/5.5e-7))
