"""Conservative routing for a spherical outer radius in a 1-Lipschitz clearance field."""
from itertools import product, count
from heapq import heappop, heappush
import numpy as np

def clear(curve, field, radius, depth=10):
    """Certify the entire control hull or recursively certify two subcurves."""
    a,b,c,d = curve
    e,f,g = (a+b)/2,(b+c)/2,(c+d)/2
    h,i = (e+f)/2,(f+g)/2
    mid = (h+i)/2
    margin = field(mid)-radius
    if not np.isfinite(margin) or margin <= 0:
        return False
    if margin > np.linalg.norm(curve-mid,axis=1).max():
        return True
    return depth > 0 and clear(np.array([a,e,h,mid]),field,radius,depth-1) and clear(
        np.array([mid,i,g,d]),field,radius,depth-1)

def route(start, end, field, radius, step, levels=3, budget=15000):
    """A* on successively finer grids. Failure means unresolved within budget."""
    start,end = np.asarray(start,float),np.asarray(end,float)
    if start.shape!=(3,) or end.shape!=(3,) or not np.isfinite([*start,*end,radius,step]).all():
        raise ValueError('invalid ports')
    if min(radius,step)<=0 or np.array_equal(start,end):
        raise ValueError('invalid dimensions')
    if any(not field(p)>radius for p in (start,end)):
        raise ValueError('blocked port')
    norm = np.linalg.norm
    def line(a,b):
        return clear(np.array([a,a,b,b]),field,radius)
    def smooth(path):
        pts = [path[0]]
        k = 0
        while k<len(path)-1:
            k = next(j for j in range(len(path)-1,k,-1) if line(path[k],path[j]))
            pts.append(path[k])
        p = np.array(pts)
        u = np.diff(p,axis=0)
        lengths = norm(u,axis=1)
        u /= lengths[:,None]
        tangents = np.vstack([u[0],(u[:-1]+u[1:])/2,u[-1]])
        for factor in (1/3,1/6,1/12,1/24,1/48,1/96):
            offsets = factor*tangents*np.minimum(np.r_[lengths[0],lengths],np.r_[lengths,lengths[-1]])[:,None]
            curves = np.stack([p[:-1],(p+offsets)[:-1],(p-offsets)[1:],p[1:]],axis=1)
            if all(clear(c,field,radius) for c in curves):
                return curves
        return None
    if line(start,end):
        return smooth([start,end])
    moves = [np.array(x) for x in product((-1,0,1),repeat=3) if any(x)]
    for level in range(levels):
        dx = step/2**level
        zero = (0,0,0)
        serial = count()
        queue = [(0,next(serial),0,zero)]
        prev,cost = {zero:None},{zero:0}
        for _ in range(budget):
            if not queue:
                break
            _,_,g,key = heappop(queue)
            if g>cost[key]:
                continue
            x = start+dx*np.array(key)
            if line(x,end):
                path = [end]
                while key is not None:
                    path.append(start+dx*np.array(key))
                    key = prev[key]
                result = smooth(path[::-1])
                if result is not None:
                    return result
                break
            for delta in moves:
                nxt = tuple(delta+key)
                y = start+dx*np.array(nxt)
                new = g+norm(y-x)
                if new>=cost.get(nxt,np.inf) or field(y)<=radius or not line(x,y):
                    continue
                prev[nxt],cost[nxt] = key,new
                heappush(queue,(new+norm(end-y),next(serial),new,nxt))
    raise RuntimeError('no certified route within search budget')

def hollow(curves, field, radius, thickness, sides=12, depth=12):
    """Refine until each complete ring-to-ring span fits a free ball.
    The two wall layers are independently selectable closed annular solids.
    """
    from .genesis56.valves import shell
    if not 0<thickness<radius or sides<6:
        raise ValueError('invalid wall')
    path = [curves[0][0]]
    def add(control, remaining):
        a,b,c,d = control
        center = (a+d)/2
        span = np.linalg.norm(d-a)
        if span <= 1e-12:
            raise ValueError('collapsed span')
        if (span <= radius and field(center)>radius+span/2 and
            max(np.linalg.norm(b-(2*a+d)/3),np.linalg.norm(c-(a+2*d)/3))<radius*.025):
            path.append(d)
            return
        if remaining<=0:
            raise ValueError('uncertified span')
        e,f,g = (a+b)/2,(b+c)/2,(c+d)/2
        h,i = (e+f)/2,(f+g)/2
        m = (h+i)/2
        add([a,e,h,m],remaining-1)
        add([m,i,g,d],remaining-1)
    for curve in curves:
        if not np.array_equal(path[-1],curve[0]):
            raise ValueError('disconnected span')
        add(curve,depth)
    axis = np.asarray(path)
    return axis, {'coat':shell(axis,radius,.8*thickness,sides),
                  'lining':shell(axis,radius-.8*thickness,.2*thickness,sides)}
