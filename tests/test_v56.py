"""V56 fine anatomy: branch trees, valves, bones, air trees, plus the checks of the shipped build.

Set HEPTAPOD_FULL=1 to rebuild the whole animal as well (about 5 minutes).
"""
import json
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from heptapod.genesis55 import core, trunk
from heptapod.genesis56 import bones, checks, export, lungs, trees, tubes, valves

SHIPPED = Path(__file__).resolve().parents[1] / "versions" / "v56"


def open_edges(f):
    e = np.sort(np.vstack((f[:, :2], f[:, 1:], f[:, [2, 0]])), axis=1); return int((np.unique(e, axis=0, return_counts=True)[1] == 1).sum())


class TreeTests(unittest.TestCase):
    def setUp(self):
        self.t = trees.grow(np.random.default_rng(1).normal(size=(3000, 3))*.05, np.array([.2, 0, 0]), .02, 8, seed=3)

    def test_parents_come_first_and_there_is_one_root(self):
        q = self.t[2]; self.assertEqual(int((q < 0).sum()), 1); self.assertTrue(np.all(q < np.arange(len(q))))

    def test_forks_follow_murray(self):
        self.assertLess(trees.murray_error(self.t), 1e-4)

    def test_branches_never_get_thicker(self):
        p, r, q = self.t; k = q >= 0; self.assertLessEqual(float((r[k]/r[q[k]]).max()), 1 + 1e-6)


class ValveTests(unittest.TestCase):
    def setUp(self):
        self.P, self.F = trunk.Parts(), trees.Forest(); self.V = valves.Valves(self.P, self.F)

    def test_passive_valve_has_no_muscle_and_holds(self):
        self.V.passive("A", "venous", [0, 0, 0], [0, 0, 1], .012, 22e3); self.assertFalse(any("muscle" in p["material"] for p in self.P)); self.assertEqual(self.V.table()["too_weak"], []); self.assertEqual(len(self.F.items), 0)

    def test_active_valve_has_muscle_nerve_and_holds(self):
        self.V.active("B", "arterial", [0, 0, 0], [0, 0, 1], .012, 45e3); self.assertTrue(any("muscle" in p["material"] for p in self.P)); self.assertEqual(self.F.items[0]["system"], "nervous"); self.assertEqual(self.V.table()["too_weak"], [])

    def test_leaflets_are_closed_solids(self):
        for v, f in valves.leaflets([0, 0, 0], [0, 0, 1], .02, 3)[0]: self.assertEqual(open_edges(f), 0); self.assertGreater(core.volume(v, f), 0)


class BoneTests(unittest.TestCase):
    def test_bones_are_closed(self):
        for v, f in (bones.vertebra(.13), bones.limb_ossicle(.126)): self.assertEqual(open_edges(f), 0); self.assertGreater(core.volume(v, f), 0)

    def test_stacked_vertebrae_do_not_cut_into_each_other(self):
        H = .1315; v, f = bones.vertebra(H); q = v + [0, 0, 2*H]; near = q[q[:, 2] < v[:, 2].max() + .01]; self.assertEqual(int(checks.inside(near, v, f).sum()), 0)


class TubeTests(unittest.TestCase):
    def test_wall_layers_fill_the_wall(self):
        for k, w in tubes.WALLS.items(): self.assertAlmostEqual(sum(x[2] for x in w), 1, places=6, msg=k)

    def test_lung_surface_law(self):
        self.assertAlmostEqual(lungs.exchange(1., 1.)["area_m2"], lungs.TISSUE*2*lungs.VOID/lungs.R_CAP)


class ViewerDataTests(unittest.TestCase):
    def test_packed_trees_can_be_read_back(self):
        F = trees.Forest(); F.add("x", "arterial", "arterial wall", "fine_artery", trees.grow(np.random.default_rng(1).normal(size=(900, 3))*.05, np.array([.2, 0, 0]), .02, 6)); h, (pb, rb, jb, tb) = export.pack_trees(F.items, 7); n = h["n"]
        a = np.frombuffer(pb, np.uint8).reshape(2, 3, n); d = a[0].astype(int) + 256*a[1].astype(int); p = np.cumsum(d, 1) % 65536/65535*(np.array(h["hi"]) - h["lo"])[:, None] + np.array(h["lo"])[:, None]; j = np.frombuffer(jb, np.uint8).reshape(3, n).astype(int); z = j[0] + 256*j[1] + 65536*j[2]; par = np.arange(n) - np.where(z & 1, -(z+1)//2, z//2)
        t = F.items[0]; k = t["parent"] >= 0; want = np.sort(np.linalg.norm(t["p"][k] - t["p"][t["parent"][k]], axis=1)); got = np.linalg.norm(p[:, :] - p[:, par], axis=0); got = np.sort(got[par != np.arange(n)])
        self.assertEqual(sum(c[2] for c in h["chunks"]), n); self.assertLess(np.abs(want - got).max(), 1e-4)

    def test_every_card_has_two_sentences(self):
        self.assertTrue(all(len(v) == 2 and all(v) for v in export.INFO.values()))


class ShippedBuildTests(unittest.TestCase):
    def test_shipped_report_passes_every_check(self):
        r = json.loads((SHIPPED/"report56.json").read_text(encoding="utf-8")); self.assertTrue(r["all_passed"], [k for k, v in r["checks"].items() if not v]); self.assertAlmostEqual(r["mass"]["total_kg"]/r["design_mass_kg"], 1, delta=.03); self.assertGreater(r["detail"]["valves"]["passive"], 500); self.assertGreater(r["detail"]["valves"]["active"], 150)

    @unittest.skipUnless(os.environ.get("HEPTAPOD_FULL"), "set HEPTAPOD_FULL=1 for the full rebuild")
    def test_full_rebuild(self):
        with tempfile.TemporaryDirectory() as d: self.assertTrue(export.run(d, log=lambda *a: None)["all_passed"])


if __name__ == "__main__":
    unittest.main()
