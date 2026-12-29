"""Measure exported contacts in metres. Shared locations do not prove an open junction."""
import json
import numpy as np
from scipy.spatial import cKDTree
from audit61 import mesh, points, p, h

index = {row[0]: i for i,row in enumerate(p)}
xyz, labels = mesh(1)
records = {}

def register(key, a, b):
    distances, neighbours = cKDTree(b).query(a)
    i = int(distances.argmin())
    records[key] = dict(gap_mm=float(distances[i]*1000), a=a[i].tolist(),
                        b=b[neighbours[i]].tolist())
    if distances[i] > .00015:
        raise ValueError((key, records[key]))

for i in range(1,8):
    for stem, bed, ring in [('nerve','nerves','nerve'),('arteries','arteries','arterial'),
                            ('veins','veins','venous')]:
        path = points(f'Toe {i} {stem} stem')
        trunk = (points('Foot nerve ring') if ring=='nerve' else
                 xyz[labels==index[f'Foot {ring} branch {i}']])
        register(f'digit/{i}/{ring}/base',path,trunk)
        register(f'digit/{i}/{ring}/tip',path,points(f'Toe {i} {bed}'))
register('plantar/nerve',points('Foot nerve stem'),points('Foot nerve ring'))
xyz,labels = mesh(0)

def centers(name, sides):
    shell = xyz[labels==index[name+' · outer coat']].reshape(2,-1,sides,3)
    axis = shell.mean(2)
    if np.max(abs(axis[0]-axis[1])) > .00015:
        raise ValueError(name)
    return axis.mean(0)

a = centers('Vein · Gonad, right',9)
b = centers('Radial vein root · Radial 3',9)
c = centers('Pelvic venous ring',14)
register('pelvis/confluence',a[-1:],b[-1:])
d = c[1:]-c[:-1]
t = np.clip(((a[-1]-c[:-1])*d).sum(1)/np.maximum((d*d).sum(1),1e-18),0,1)
near = c[:-1]+t[:,None]*d
if __name__ == "__main__":
    print(json.dumps(dict(limb_template_contacts=len(records)-1,
        max_gap_mm=max(r['gap_mm'] for r in records.values()),
        pelvic_ring_axis_distance_mm=float(np.linalg.norm(near-a[-1],axis=1).min()*1000),
        contacts=records),indent=2))
