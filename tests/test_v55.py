"""V55 anatomy: fast geometry and physics tests, plus the checks of the shipped build.

Set HEPTAPOD_FULL=1 to rebuild the whole animal as well (about 2-3 minutes).
"""
import json
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from heptapod.genesis55 import checks, core, info, limb, organs, plan, route

SHIPPED = Path(__file__).resolve().parents[1] / "versions" / "v55" / "report55.json"


class KernelTests(unittest.TestCase):
    def test_surface_nets_volume_and_orientation(self):
        p, lo, _ = core.grid([-1.2]*3, [1.2]*3, .08)
        v, f = core.surface_nets(np.linalg.norm(p, axis=-1) - 1, lo, .08, relax=1)
        self.assertAlmostEqual(core.volume(v, f) / (4*np.pi/3), 1, delta=.02)

    def test_sweep_is_closed_and_has_the_right_volume(self):
        v, f = core.sweep(np.array([[0, 0, z] for z in np.linspace(0, 2, 9)]), .1, 48)
        self.assertAlmostEqual(abs(core.volume(v, f)) / (np.pi*.01*2), 1, delta=.01)
        e = np.sort(np.vstack((f[:, :2], f[:, 1:], f[:, [2, 0]])), axis=1)
        self.assertTrue(np.all(np.unique(e, axis=0, return_counts=True)[1] == 2))

    def test_tube_map_matches_exact_distance(self):
        path = np.array([[0, 0, 0.], [.3, .1, .2], [.5, .4, .3]]); m = core.TubeMap([(path, .05)], [-.3]*3, [.9]*3)
        q = np.random.default_rng(1).uniform(-.1, .6, (4000, 3)).astype(np.float32); d = core.line_field(q, path, .05); near = np.abs(d) < .05
        self.assertLess(np.abs(m(q) - d)[near].max(), .006)

    def test_murray_law_in_organ_trees(self):
        cloud = np.random.default_rng(2).normal(size=(4000, 3))*.05
        r = np.array([x[1] for x in route.bisect_tree(cloud, [.2, 0, 0], .02, 5)])
        self.assertAlmostEqual(np.sum(r[np.isclose(r, .02*2**(-1/3))]**3), .02**3, delta=1e-12)


class PlanTests(unittest.TestCase):
    def test_limb_roots_no_longer_overlap(self):
        self.assertGreater(2*plan.HIP_R*np.sin(np.pi/7) - 2*plan.LIMB_R0, .1)

    def test_limb_section_parts_are_disjoint(self):
        clearance, pair = limb.section_audit()
        self.assertGreater(clearance, 0, pair)

    def test_body_is_mirror_symmetric(self):
        for a, b in ((1, 6), (2, 5), (3, 4)):
            self.assertAlmostEqual(np.cos(plan.ANG[a]), -np.cos(plan.ANG[b])); self.assertAlmostEqual(np.sin(plan.ANG[a]), np.sin(plan.ANG[b]))

    def test_vertical_loads_balance(self):
        f = checks.stance(20000, (0, 2, 3, 4, 6), (.05, -.02)); a = plan.ANG[[0, 2, 3, 4, 6]]
        self.assertAlmostEqual(f.sum(), 20000*plan.G, delta=1e-6*f.sum())
        self.assertAlmostEqual(float(f @ (plan.FOOT_R*np.cos(a))) / f.sum(), .05, places=9)

    def test_every_organ_reaches_its_volume_without_overlap(self):
        b = plan.sizes(21000); K = organs.Packing(organs.specs(b), organs.fixed(b), h=.05); v = K.solve(120)
        big = np.array([o["volume"] > .02 for o in K.O]); t = np.array([o["volume"] for o in K.O])
        self.assertLess(np.abs(v/t - 1)[big].max(), .12)
        g = K.F - K.w[:, None]; inside = (g < 0) & (g <= g.min(0)); self.assertLessEqual(int(inside.sum(0).max()), 1)

    def test_notes_are_complete(self):
        self.assertTrue(all(len(v) == 2 and all(v) for v in info.INFO.values()))


class ShippedBuildTests(unittest.TestCase):
    def test_shipped_report_passes_every_check(self):
        r = json.loads(SHIPPED.read_text(encoding="utf-8"))
        self.assertTrue(r["all_passed"], [k for k, v in r["checks"].items() if not v])
        self.assertAlmostEqual(r["mass"]["total_kg"] / r["design_mass_kg"], 1, delta=.03)

    @unittest.skipUnless(os.environ.get("HEPTAPOD_FULL"), "set HEPTAPOD_FULL=1 for the full rebuild")
    def test_full_rebuild(self):
        from heptapod.genesis55.export import run
        with tempfile.TemporaryDirectory() as d:
            self.assertTrue(run(d, log=lambda *a: None)["all_passed"])


if __name__ == "__main__":
    unittest.main()
