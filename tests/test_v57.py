"""V57 voice organ: physics checks, sounds that must appear, and the shipped report."""
import json
from pathlib import Path
import shutil
import unittest

import numpy as np
from heptapod.voice57 import geometry, organ, verify, voices

SHIPPED = Path(__file__).resolve().parents[1] / "versions" / "v57"
HAS_CC = any(shutil.which(c) for c in ("cc", "gcc", "clang"))
UP = verify.P_UP


@unittest.skipUnless(HAS_CC, "needs a C compiler")
class PhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.ok = verify.run()

    def test_all_physics_checks(self):
        self.assertTrue(all(self.ok.values()), [k for k, v in self.ok.items() if not v])

    def test_no_breath_no_sound(self):
        o, _ = organ.simulate(organ.score(.5, p_res=0., gap1=.0003, gap2=.0004), organ.params("air")); self.assertLess(np.abs(o).max(), 1e-3)

    def test_tighter_folds_speak_higher(self):
        f = []
        for x in (20., 36.):
            o, d = organ.simulate(organ.score(2., p_res=UP(3000), f1=x, gap1=.0004, gap2=.012), organ.params("air")); f.append(verify.pitch(d["flow1"][1500:], 2000., 6, 200)[0])
        self.assertGreater(f[1], 1.3*f[0])

    def test_bigger_bubbles_ring_lower(self):
        r = self.data["bubble pitch"]["rows"]; self.assertGreater(r[0]["simulated_Hz"], r[1]["simulated_Hz"]); self.assertGreater(r[1]["simulated_Hz"], r[2]["simulated_Hz"])

    def test_same_score_gives_the_same_sound(self):
        c = next(x for x in voices.catalogue() if x["key"] == "click"); self.assertTrue(np.array_equal(voices.render(c)[0], voices.render(c)[0]))

    def test_every_call_is_audible_and_stable(self):
        for c in voices.catalogue():
            y, d, p = voices.render(c); self.assertTrue(np.isfinite(y).all(), c["key"]); self.assertGreater(verify.level(y), 45, c["key"])


class GeometryTests(unittest.TestCase):
    def test_parts_are_closed_and_named_once(self):
        ps = geometry.build(); self.assertEqual(len({p["name"] for p in ps}), len(ps))
        for p in ps:
            f = p["f"]; e = np.sort(np.vstack((f[:, :2], f[:, 1:], f[:, [2, 0]])), axis=1); self.assertFalse((np.unique(e, axis=0, return_counts=True)[1] == 1).any(), p["name"])


class ShippedTests(unittest.TestCase):
    def test_report_and_files(self):
        r = json.loads((SHIPPED/"report57.json").read_text(encoding="utf-8")); self.assertTrue(r["all_passed"]); self.assertEqual(len(r["sounds"]), 16); self.assertEqual(len(list((SHIPPED/"sounds").glob("*.wav"))), 16)

    def test_every_sound_says_where_its_idea_comes_from(self):
        self.assertTrue(all(c["basis"] in {"film", "claim", "novella", "script", "extra"} and c["why"] and c["mech"] for c in voices.catalogue()))


if __name__ == "__main__":
    unittest.main()
