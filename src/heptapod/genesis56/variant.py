"""What V56 changes in the V55 body plan before it is packed and routed."""
import numpy as np
from heptapod.genesis55 import plan as P, organs as O
from heptapod.genesis55.core import resample
from heptapod.genesis56 import bones

JOINED = {"arch|radial nerve", "radial nerve|arch", "column|arch", "arch|column", "arch|ilium", "ilium|arch", "arch|limb nerve root", "limb nerve root|arch", "crown strut|column", "column|crown strut", "crown strut|arch", "arch|crown strut", "crown strut|radial nerve", "radial nerve|crown strut"}


def sizes(M):
    b = P.sizes(M); b["lung_L"] *= 1.6                      # more exchange tissue; the air sacs still make up the flow
    return b


def fixed(b):
    R = O.fixed(b)
    for j in range(7):
        t = np.array([-np.sin(P.ANG[j]), np.cos(P.ANG[j]), 0])
        for k, s in (("radial artery", -1), ("radial vein", 1)):
            q, r, sy = R[f"{k}{j}"]; z = q[:, 2]; R[f"{k}{j}"] = (O.inner(P.ANG[j], z, P.WALL*P.wall_scale(z) + .154) + s*.0205*t, r, sy)     # moved inward to clear the nerve arch
        R[f"arch{j}"] = (resample(R[f"radial nerve{j}"][0], 30), .034, "skeleton"); R[f"crown strut{j}"] = (bones.crown_struts(j), .037, "skeleton")
    q, r, sy = R["colon"]; q = q.copy(); q[:, 1] = np.where(q[:, 1] < 0, .945*q[:, 1], q[:, 1]); R["colon"] = (q, r, sy)
    return R


def specs(b):
    S = O.specs(b); A = P.ANG
    S.append(O.organ("ink mucus gland", "ink", "gland", .0055, [((.33, -.06, 3.10), (.08, .08, .08))]))
    for j in range(7):
        S.append(O.organ(f"ink reservoir {j+1}", "ink", "ink wall", .0016, [(O.polar(A[j] - .30, .575, 3.07), (.06, .06, .06))], wall=.0060, lumen="ink"))
    return S


def trees(tree, c):
    own, R, hip, port, duct, near = c["own"], c["R"], c["hip"], c["port"], c["duct"], c["near"]
    tree("Mucus duct", "ink", [port("ink sac", own["ink mucus gland"])], duct(.0075), "ink wall", [("ink mucus gland", 1)])
    tree("Ink main", "ink", [port("ink sac", own["buccal mass"])], duct(.0085), "ink wall", [(f"ink reservoir {j+1}", 1) for j in (0, 6, 1, 5, 2, 4, 3)])
    st = {f"limb {j+1}": hip(j, -36, .212, -.09) for j in range(7)}
    tree("Ink leg link", "ink", [port(f"ink reservoir {j+1}", st[f"limb {j+1}"][None]) for j in range(7)], duct(.0085), "ink wall", [(n, 1) for n in st], st)
    st = {f"limb {j+1}": hip(j, -70, .216, -.09) for j in range(7)}
    tree("Lymph trunk", "immune", c["R"]["cava.upper"][0][4:20], lambda f: .0046*f**.30, "lymph", [("liver R", 1), ("intestine", 3), ("spleen", 1)] + [(n, 1) for n in st], st)
    tree("Hydraulic balance line", "hydraulic", [port("hydraulic bladder 1", own["hydraulic bladder 2"])], duct(.0085), "hydraulic wall", [(f"hydraulic bladder {k}", 1) for k in (2, 7, 3, 6, 4, 5)])
