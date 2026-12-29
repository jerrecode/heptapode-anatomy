# Development ledger

Frozen plan commit b4dde21. Check with sha256sum -c docs/GENESIS_PLAN.sha256.
Use repository root, NumPy and SciPy, Node for JS, and optional Linux Mesa for shader linking. Keep V60 HTML available. The generated viewer retains the V61 name for compatibility. Heart beat and Bellows motion are independent controls.

```bash
export PYTHONPATH="$PWD/src"
export OPENBLAS_NUM_THREADS=1
python tools/v61/make61.py
python tools/v61/ports62.py > ports62.json
python tools/v61/pump64.py
python tools/v61/motion61.py
node tools/v61/check61.js
python tools/v61/shader61.py
python -m unittest discover -s tests -p test_route62.py
```

- 61a–c partial. Refit 798 of 850 fibre chains. JS parsed and two GLES programs linked. 18 chamber and bellows surfaces, 56,470 triangles, 252 sampled poses with no reversed normals, minimum area ratio 0.702. No continuous clearance proof, manual Android interaction pass or full moving port audit. Browser branch strokes still simplify fine tubes.
- 62a,d partial. 43 nearest-point contacts on the shared limb template within 0.036 mm. IDs identify measurements, not welded geometry. Gonad R and radial vein 3 terminate 0.01574 mm apart, about 0.544 mm from the pelvic ring axis. Treat as candidate confluence. Preserve the raw overlap until lumen continuity is proven. Historical flag mapping remains open.
- 62b,63a prototypes. Four route and mesh tests passed. A* refines globally on failure. Cubic hull bounds and span balls rely on a supplied 1-Lipschitz free-distance function. Separate hollow coat and lining reuse existing shell code. No self-contact proof, global model field, trunk lane allocation, endpoint tangent constraints or deployed route replacement. 62c and 63b–c open.
- 64a partial. A separate 7-compartment pressure model uses V59 volumes and a hypothetical rate of 65% maximum. Four check valves. Systemic stroke 17.2121 and 17.2005 L at 600 and 1200 steps per beat, blood volume error below 8e-12 L. The viewer interpolates normalized chamber traces. Tissue motion remains illustrative. 64b–c and 65–70 open. V60 anoxia still drives gas through the voice circuit.
- Local integrated baseline subset. verify60.py passed inventory and restart checks with 0.77% work refinement change. Geometry has its own gate. Initial discovery ran 66 tests with 3 skips and 4 import errors under relative PYTHONPATH. Rerunning the affected test_regression.py suite with absolute PYTHONPATH passed all 19. Full rebuild and complete remote checkout regression remain unverified.

Next implement a pelvic branch junction with explicit ports and a connected fluid domain, then audit trans-wall motion before replacing historical routes.
