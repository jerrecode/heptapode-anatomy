"""Cross-check migrated models against the unchanged legacy implementations.

Both sides use the same committed V50 resources. The old flat modules are
imported only in a child process with the historical working directory.
"""
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np
from heptapod.paths import read_baseline_json
from heptapod.physiology import physiology47, physiology48, physiology49, physiology51, voice47

BASE=Path(__file__).resolve().parents[1]/"versions"/"v50"


class MigrationParityTests(unittest.TestCase):
    def assert_tree_equal(self,a,b):
        if isinstance(a,dict):
            self.assertEqual(a.keys(),b.keys())
            for key in a:self.assert_tree_equal(a[key],b[key])
        elif isinstance(a,list):
            self.assertEqual(len(a),len(b))
            for x,y in zip(a,b):self.assert_tree_equal(x,y)
        elif isinstance(a,(int,float)):
            np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-12)
        else:self.assertEqual(a,b)

    def test_legacy_and_packaged_physiology(self):
        code="""
import json
import physiology47 as p47, physiology48 as p48, physiology49 as p49, physiology51 as p51, voice47
with open('physiology47_trace.json') as f: trace=json.load(f)
r=dict(gut=p47.gut_run(),respiratory=p47.respiration_run(),
       replay=p48.simulate(trace['gut'],trace['respiratory']),
       gas_blood=p49.run(),motor_feedback=p51.run(),voice=voice47.run())
print(json.dumps(r))
"""
        old=json.loads(subprocess.check_output([sys.executable,"-c",code],cwd=BASE,text=True))
        trace=read_baseline_json("physiology47_trace.json",BASE)
        new=dict(gut=physiology47.gut_run(baseline_dir=BASE),
                 respiratory=physiology47.respiration_run(baseline_dir=BASE),
                 replay=physiology48.simulate(trace["gut"],trace["respiratory"]),
                 gas_blood=physiology49.run(baseline_dir=BASE),
                 motor_feedback=physiology51.run(baseline_dir=BASE),
                 voice=voice47.run(baseline_dir=BASE))
        self.assert_tree_equal(old,new)
        # Numerical acceptance independent of parity.
        self.assertLess(new["gut"]["max_mass_residual_kg"],1e-9)
        self.assertLess(new["respiratory"]["max_species_balance_residual_mol"],1e-8)
        for key in ("gas_blood","motor_feedback"):
            self.assertLess(new[key]["max_residual_mol"],1e-10)
            self.assertLess(new[key]["energy_residual_J"],1e-7)
