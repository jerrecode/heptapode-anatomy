"""V59: the voice organ inside the body, organ sizes, and the checks of the shipped build.

Set HEPTAPOD_FULL=1 to rebuild the whole animal as well (about 7 minutes).
"""
import base64
import json
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from heptapod.genesis55 import organs, plan
from heptapod.genesis59 import export, info, sound, variant

SHIPPED = Path(__file__).resolve().parents[1] / "versions" / "v59"


class PlanTests(unittest.TestCase):
    def test_every_sounding_part_has_a_clip_and_a_text(self):
        clips = json.loads(sound.CACHE.read_text(encoding="utf-8"))["clips"]
        self.assertEqual(set(clips), set(sound.CLIPS))
        for k, v in info.SOUND.items(): self.assertIn(k, export.INFO); self.assertIn("choir" if v == "call" else v, clips)

    def test_clips_are_mp3(self):
        for c in json.loads(sound.CACHE.read_text(encoding="utf-8"))["clips"].values(): b = base64.b64decode(c["mp3"]); self.assertTrue(b[:3] == b"ID3" or b[0] == 0xff)

    def test_hammer_units_do_not_touch_each_other(self):
        from heptapod.voice57.organ import LISTS
        z, r = variant.HAMMER_Z, [x + .0082 for x in LISTS["pl_r"]]
        for k in (0, 1): self.assertLess(z[k] + r[k], z[k+1] - r[k+1] + 1e-9)

    def test_voice_tubes_end_at_the_skin(self):
        for s in (-1, 1): q = variant.outlet(s); self.assertLess(q[-1][1], -.6); self.assertGreater(q[-1][0]*s, .1)

    def test_crossing_vessels_flatten_a_little(self):
        a = np.stack((np.linspace(-1, 1, 41), np.zeros(41), np.zeros(41)), 1); b = a[:, [1, 0, 2]] + [0, 0, .018]; r = np.full(41, .01); _, out, done = variant.after_relax([("t", 0, "a"), ("u", 0, "b")], [a, b], [r, r])
        self.assertEqual(len(done), 1); self.assertLess(out[0].min(), .01); self.assertGreaterEqual(out[0].min(), .0082 - 1e-9); self.assertEqual(out[0][0], .01)

    def test_steep_field_keeps_the_surface(self):
        o = dict(blobs=[((0, 0, 0), (.1, .1, .1))], k=.02); p = np.array([[.05, 0, 0], [.1, 0, 0], [.2, 0, 0]], np.float32); f, g = organs.raw_field(o, p), organs.raw_field(dict(o, steep=2.5), p); np.testing.assert_allclose(g, 2.5*f, atol=1e-6)


class ShippedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.r = json.loads((SHIPPED/"report59.json").read_text(encoding="utf-8"))

    def test_all_checks_passed(self): self.assertTrue(self.r["all_passed"]); self.assertGreaterEqual(len(self.r["checks"]), 32)

    def test_organ_sizes(self): self.assertLess(abs(self.r["audit"]["organ_volume"]["worst_error"]), .10)

    def test_voice_fits(self):
        v = self.r["detail"]["voice"]; self.assertEqual(v["clashes"], []); self.assertEqual(len(v["drums"]), 6)
        for x in v["volumes_L"].values(): self.assertAlmostEqual(x["body"]/x["sound_model"], 1, delta=.05)

    def test_files(self):
        for n in ("viewer59.html", "heptapod59.glb", "sections59.png", "README_v59.md"): self.assertTrue((SHIPPED/n).exists(), n)

    @unittest.skipUnless(os.environ.get("HEPTAPOD_FULL"), "set HEPTAPOD_FULL=1 for the full rebuild")
    def test_full_rebuild(self):
        with tempfile.TemporaryDirectory() as d: self.assertTrue(export.run(d, log=lambda *a: None)["all_passed"])


if __name__ == "__main__":
    unittest.main()
