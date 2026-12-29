import unittest
import numpy as np
from heptapod.route62 import route, clear

class Routing(unittest.TestCase):
    def test_detour(self):
        field = lambda x:min(1.3-max(abs(x)), np.linalg.norm(x)-.35)
        curves = route([-1,0,0],[1,0,0],field,.1,.25)
        self.assertGreater(len(curves),1)
        for c in curves:
            self.assertTrue(clear(c,field,.1))
        np.testing.assert_allclose(curves[:-1,3],curves[1:,0])
        np.testing.assert_allclose(curves[:-1,3]-curves[:-1,2],curves[1:,1]-curves[1:,0])
    def test_blocked(self):
        field = lambda x:min(.65-max(abs(x)),abs(x[0])-.05)
        with self.assertRaises(RuntimeError):
            route([-.5,0,0],[.5,0,0],field,.1,.25,levels=1)
    def test_wall(self):
        c = np.array([[0.,0,0],[.3,0,0],[.7,0,0],[1,0,0]])
        field = lambda x:np.linalg.norm(x-[.173,.05,0])
        self.assertFalse(clear(c,field,.06))
        self.assertTrue(clear(c,field,.04))

    def test_annular_layers(self):
        from heptapod.route62 import hollow
        field = lambda x:min(1.3-max(abs(x)), np.linalg.norm(x)-.35)
        curves = route([-1,0,0],[1,0,0],field,.05,.25)
        path,layers = hollow(curves,field,.05,.01)
        for name,(v,f) in layers.items():
            edges = np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]])
            _,counts = np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
            self.assertTrue(np.all(counts==2))
            self.assertEqual(len(v)-len(counts)+len(f),0)
            self.assertGreater(min(map(field,v)),0)
        inner = layers['lining'][0].reshape(2,len(path),12,3)[1]
        np.testing.assert_allclose(np.linalg.norm(inner-path[:,None],axis=2),.04,atol=1e-6)
