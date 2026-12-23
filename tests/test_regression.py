"""Numerical and architectural regressions for the packaged V54.1 checkpoint."""
import ast
import importlib
import json
import os
from pathlib import Path
import pkgutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import wave

import numpy as np
import heptapod
from heptapod import legacy, paths, reintegration
from heptapod.anatomy import bundle, closure, digit44, fibers46, foot43, joints, morph, taper
from heptapod.mechanics import chain, coupled, motor46
from heptapod.physiology import physiology45, physiology47, physiology48, physiology49, physiology51, vascular45, voice47

BASE = Path(__file__).resolve().parents[1] / "versions" / "v50"
ROOT = BASE.parents[1]


class ArchitectureTests(unittest.TestCase):
    def test_imports_independent_of_cwd_and_data(self):
        # Even physiology modules must not load a missing resource at import time.
        code = """
import importlib, pathlib, pkgutil, sys, heptapod
before = list(sys.path)
for spec in pkgutil.walk_packages(heptapod.__path__, heptapod.__name__ + '.'):
    importlib.import_module(spec.name)
assert sys.path == before
assert not pathlib.Path('report54.json').exists()
"""
        with tempfile.TemporaryDirectory() as d:
            env = dict(os.environ, HEPTAPOD_BASELINE_DIR=str(Path(d)/"missing"))
            subprocess.run([sys.executable, "-c", code], cwd=d, env=env, check=True)
            self.assertEqual(list(Path(d).iterdir()), [])

    def test_absolute_imports(self):
        package = Path(heptapod.__file__).parent
        names = {p.stem for p in package.rglob("*.py")} - {"__init__", "__main__"}
        for path in package.rglob("*.py"):
            tree = ast.parse(path.read_text())
            for node in ast.walk(tree):
                if isinstance(node, ast.ImportFrom):
                    self.assertEqual(node.level, 0, path)
                    if node.module:
                        self.assertNotIn(node.module.split(".")[0], names, path)
                elif isinstance(node, ast.Import):
                    for alias in node.names:
                        self.assertNotIn(alias.name.split(".")[0], names, path)

    def test_paths_precedence_and_missing_file(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p/"sample.json").write_text('{"value":7}',encoding="utf-8")
            with patch.dict(os.environ, {paths.BASELINE_ENV: str(p)}):
                self.assertEqual(paths.baseline_path(), p.resolve())
                self.assertEqual(paths.read_baseline_json("sample.json"), {"value":7})
                self.assertEqual(paths.baseline_path(BASE), BASE)
                with self.assertRaises(FileNotFoundError):
                    paths.baseline_file("absent.json")
                with self.assertRaises(ValueError):
                    paths.baseline_file("../sample.json")
                with self.assertRaises(FileNotFoundError):
                    paths.baseline_path(p/"missing")
            # Explicit paths must win over the environment even if the env path is invalid.
            with patch.dict(os.environ, {paths.BASELINE_ENV: str(p/"missing")}):
                self.assertEqual(paths.baseline_path(p), p.resolve())

    def test_default_paths_from_foreign_directory(self):
        with tempfile.TemporaryDirectory() as d:
            env = dict(os.environ); env.pop(paths.BASELINE_ENV, None)
            code = "from heptapod.paths import baseline_path; print(baseline_path())"
            result = subprocess.check_output([sys.executable, "-c", code], cwd=d, env=env, text=True)
            self.assertEqual(Path(result.strip()), BASE)

    def test_legacy_stage_order_and_cwd(self):
        expected = ["organs47.py","pack47.py","whole47.py","verify47.py","backlog47.py",
                    "physiology47.py","voice47.py","physiology48.py","physiology49.py",
                    "viewer47.py","export47.py","viewer50.py","verify46.py","verify45.py"]
        self.assertEqual([s for _,s in legacy.plan("all")], expected)
        self.assertEqual([s for _,s in legacy.plan("refresh",True)], expected[7:12]+["test_viewer47.mjs","test_viewer50.mjs"])
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            for script in expected:
                (root/script).touch()
            with patch("heptapod.legacy.subprocess.run") as runner:
                cwd=Path.cwd()
                legacy.run("all",baseline_dir=root)
                self.assertEqual(Path.cwd(),cwd)
                self.assertEqual([c.args[0][1] for c in runner.call_args_list],expected)
                self.assertTrue(all(c.kwargs=={"cwd":root.resolve(),"check":True} for c in runner.call_args_list))
            with self.assertRaises(ValueError):
                list(legacy.plan("not-a-stage"))

    def test_command_help_outside_checkout(self):
        with tempfile.TemporaryDirectory() as d:
            for cmd in ([sys.executable,"-m","heptapod","--version"],
                        [sys.executable,str(ROOT/"run50.py"),"--help"],
                        [sys.executable,str(ROOT/"run54.py"),"--help"],
                        [sys.executable,str(ROOT/"versions/v54/reintegrate54.py"),"--help"]):
                subprocess.run(cmd,cwd=d,check=True,capture_output=True,text=True)


class GeometryMechanicsTests(unittest.TestCase):
    def test_taper_constraints(self):
        t,s,r=taper.design()
        self.assertEqual(len(t),2001)
        self.assertEqual(s[0],1.)
        self.assertLessEqual(np.max(abs(np.diff(s)/np.diff(t))),1.4+1e-10)
        self.assertLessEqual(r["adaptive"]["peak_util"],.60+1e-10)
        self.assertLessEqual(r["adaptive"]["peak_stress_MPa"],40.+1e-8)
        self.assertLess(r["adaptive"]["volume_m3"],r["baseline"]["volume_m3"])

    def test_joint_inverse_and_continuous_paths(self):
        rng=np.random.default_rng(42)
        t=rng.uniform(.001,.999,1000);u,v=rng.uniform(-.2,.2,(2,1000))
        got=joints.inverse(joints.sweep(t,u,v))
        np.testing.assert_allclose(got,[t,u,v],rtol=0,atol=1e-8)
        t=np.linspace(.0001,.9999,2401)
        self.assertTrue(np.all(joints.labels(t,.225,0)==10))
        self.assertTrue(np.all(joints.labels(t,-.225,0)==11))
        for a in [-1,1]:
            for b in [-1,1]:
                self.assertTrue(np.all(joints.labels(t,a*.075,b*.29)==6))

    def test_compact_bundle_volume_and_load(self):
        t=np.linspace(0,1,10001)
        vols=[np.trapezoid(np.pi*bundle.closed_radius(t,s)**2/7,t)*.78*s for s in (.7,1.,1.4)]
        np.testing.assert_allclose(vols,vols[0],rtol=1e-12)
        for c in np.linspace(0,1,11):
            a,r,_,off=morph.profile(c)
            self.assertAlmostEqual(np.trapezoid(r*r,a)/2,np.pi/7,places=12)
            self.assertGreater(np.min((.5+off+r*np.cos(a))*np.sin(np.pi/7)-abs(r*np.sin(a))*np.cos(np.pi/7)),-1e-5)
        for load in [0.,7000.,49000.,98000.]:
            x=closure.isolation(load)
            self.assertAlmostEqual(x["ring_N"]+x["core_N"],load,places=7)
            self.assertGreaterEqual(x["indirect_pressure_Pa"],0.)
        with self.assertRaises(ValueError): bundle.support(-1.)

    def test_full_digit_material_and_fibers(self):
        d=digit44.Digit(2,foot43.Control(.55,1.15,.84),foot43.uneven)
        p=np.array([[.2,.015,.006],[.55,.006,-.007]])
        np.testing.assert_allclose(d.inverse(d.forward(p)),p,atol=2e-8,rtol=0)
        tracks,receptors=fibers46.tracks()
        self.assertEqual(len(tracks),313)
        for track in tracks:
            self.assertTrue(np.all(digit44.reference_material(track["p"])==track["mat"]))

    def test_coupled_dynamics(self):
        q=np.zeros((7,23))
        M,h,_=coupled.terms(q,q)
        np.testing.assert_allclose(M,M.transpose(0,2,1),atol=1e-12)
        self.assertGreater(np.linalg.eigvalsh(M).min(),0.)
        q0,tr0=coupled.run(a=0,b=0,external=0,g=0,duration=.1)
        self.assertTrue(np.all(q0==0) and np.all(tr0==0))
        q,_=coupled.run(duration=.1)
        p=chain.skeleton(q)
        self.assertEqual(q.shape,(7,23))
        np.testing.assert_allclose(np.linalg.norm(np.diff(p,axis=1),axis=-1),np.broadcast_to(coupled.L,(7,24)),atol=1e-12,rtol=0)
        with self.assertRaises(ValueError): coupled.run(a=-1)

    def test_v54_export_checkpoint(self):
        with tempfile.TemporaryDirectory() as d:
            subprocess.run([sys.executable,str(ROOT/"run54.py"),"--output-dir",d],cwd=d,check=True,capture_output=True,text=True)
            report=json.loads((Path(d)/"report54.json").read_text())
            self.assertEqual([report["segments"],report["joints"],report["paths"]],[168,161,42])
            self.assertAlmostEqual(report["limb_volume_m3"],.9038988971178628,places=10)
            self.assertAlmostEqual(report["minimum_same_station_envelope_clearance_m"],-.5292136819029344,places=10)
            self.assertAlmostEqual(report["transient_angle_difference_rad"],.00011414817938398998,places=10)
            self.assertIn("root overlap unresolved",report["limitations"])
            with np.load(Path(d)/"state54.npz",allow_pickle=False) as state:
                self.assertEqual(state["angles"].shape,(10,7,23))
                self.assertEqual(state["paths"].shape,(42,2401,3))
                self.assertTrue(all(np.isfinite(state[k]).all() for k in state.files))


class PhysiologyTests(unittest.TestCase):
    def test_motor_oracle_and_checkpoint(self):
        rng=np.random.default_rng(46)
        q=rng.uniform(motor46.LO,motor46.HI,motor46.SHAPE)
        a=rng.random(motor46.SHAPE+(2,))
        cap=rng.uniform(.1,1,(7,7)); stop=rng.uniform(.15,1.3,(7,7))
        np.testing.assert_allclose(motor46.implicit_step(q,a,cap,stop,.02),
                                   motor46.implicit_bisection(q,a,cap,stop,.02),atol=2e-7,rtol=0)
        state=motor46.State.new()
        command=np.zeros(motor46.SHAPE);command[2,4,0]=.8
        for _ in range(300):
            state.advance(command,np.full((7,7),1.25),np.zeros((7,7)),.01)
        c=state.q[...,0].copy()
        self.assertGreater(c[2,4],.7);c[2,4]=0
        self.assertLess(c.max(),1e-7)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"motor.json";state.save(p)
            np.testing.assert_array_equal(motor46.State.restore(p).q,state.q)

    def test_vascular_kcl_and_peripheral_oxygen(self):
        controls=[foot43.Control(0.,1.,1.)]*7
        a=np.zeros(7)
        normal=vascular45.solve_foot(controls,a)
        compressed=vascular45.solve_foot(controls,a,external=15000)
        zero=vascular45.solve_foot(controls,a,head=0)
        self.assertLess(normal["kcl"],1e-12)
        self.assertLess(compressed["flow"].sum(),normal["flow"].sum())
        self.assertLess(abs(zero["flow"]).max(),1e-14)
        s=physiology45.State.new()
        s.advance(np.zeros((7,7,8)),np.ones((7,7)),1.)
        self.assertLess(abs(s.residual()),1e-10)
        self.assertTrue((s.store>=0).all())

    def test_ink_mass_balance(self):
        r=foot43.ink(np.full(7,7000.),np.ones(7),duration=2.,baseline_dir=BASE)
        self.assertLess(abs(r["balance_error_ml"]),1e-8)
        self.assertTrue(all(v>0 for v in r["emitted_ml"]))

    def test_gut_and_respiration(self):
        atlas=physiology47.load(BASE)
        g=physiology47.gut_run(duration=3.,meal_scale=0,atlas=atlas)
        r=physiology47.respiration_run(duration=1.,drive=0,voice=False,atlas=atlas)
        self.assertEqual(g["absorbed_kg"][2],0.)
        self.assertLess(g["max_mass_residual_kg"],1e-9)
        self.assertLess(r["max_species_balance_residual_mol"],1e-8)
        self.assertEqual(r["voice_exhaust_mol"],[0.,0.,0.])

    def test_metabolic_replay_conservation(self):
        data=paths.read_baseline_json("physiology47_trace.json",BASE)
        r=physiology48.simulate(data["gut"],data["respiratory"],duration=2.)
        self.assertLess(r["max_species_residual_mol"],1e-10)
        self.assertLess(r["energy_residual_J"],1e-7)
        self.assertGreater(r["work_J"],0.)

    def test_gas_blood_conservation_and_anoxia(self):
        for module in (physiology49,physiology51):
            with self.subTest(model=module.__name__):
                r=module.run(duration=1.,baseline_dir=BASE)
                self.assertLess(r["max_residual_mol"],1e-10)
                self.assertLess(r["energy_residual_J"],1e-7)
                z=module.run(duration=1.,initial_o2=0.,exchange=False,baseline_dir=BASE)
                self.assertEqual(z["work_budget_J"],0.)
                self.assertEqual(z["oxygen_exchange_mol"],0.)
                with self.assertRaises(ValueError):
                    module.run(dt=-.01,baseline_dir=BASE)

    def test_voice_output_explicit(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"nested"/"voice.wav"
            r=voice47.run(fs=8000,duration=.25,baseline_dir=BASE,output_path=p)
            self.assertLessEqual(r["output_peak"],1.)
            with wave.open(str(p),"rb") as f:
                self.assertEqual(f.getframerate(),8000)
                self.assertEqual(f.getnframes(),2000)


if __name__ == "__main__":
    unittest.main()
