# Heptapod Genesis – V44

Original speculative seven-radial organism engineering prototype. V44 extends V43
rather than replacing its organ models. SI units. The previously adopted 10,000 kg
body mass, 4.9 m/s² gravity and all material and physiological parameters are
hypotheses; no alien histology or empirical calibration exists.

## Interactive atlas

Open `viewer44.html` in a recent browser (offline, no CDN, no server).
Five views: whole-body layer explorer (5,098 repaired model primitives), independent
seven-digit foot morph, material cross sections, protected ink reservoir support,
and local eight-bed perfusion. The 3D surfaces are projected sampled geometry;
they are not a full deforming organ simulation. Mixed digit poses share a
common lift and are not solved contact equilibria.

`models44/composite_body.glb` provides the static internal anatomy with the new
spread feet, grouped into 33 tissue meshes. It contains overlapping component
surfaces rather than a boolean-unioned or FEM-ready mesh. V43 individual foot
meshes remain in `models43/`. The three V44 digit tissue PNGs are exact reference
field cross sections. The local browser executable was missing; the JS mock
harness executed all five modes and selected control changes but did not verify
actual visual output or Android performance.

## Reproduce with separate stages

```bash
python -m pip install -r requirements.txt
python vascular44.py
python digit44.py
python perfusion44.py
python anatomy44.py
python verify44.py
python viewer44.py
node test_viewer44.mjs
python export44.py
```

Optional real browser test (Playwright and a working Chromium executable):
`python test_viewer44.py`. Legacy stages including locomotion, support, ink and
geometry are documented in README_v43.md and run_stage.py. Each stage runs in a
separate process and releases its working data before the next stage. No
full-resolution voxel field is retained or simulated simultaneously.

## Changes and numerical checks

- Repacked the artery, vein and hydrostatic service duct in all seven primary
  limbs into distinct normal-frame corridors; original 168 affected limb artery
  segments are no longer flagged. Maximum join gap zero. The raw outer-wall
  screen covered 85,176 points and found zero intersections with the selected
  protected structures. Residual trunk/legacy outlet lumen findings are retained,
  not suppressed. Remaining preassembly findings: 13 blood, 17 hydraulic fluid,
  15 gas, 2 urine and 7 legacy ink outlets (54 tubes). This is not a continuous
  collision proof; it checks sampled positions and named neighboring components.
- 28 non-background tissue labels within each terminal digit, including axial
  and peripheral nerves, eight longitudinal muscular lobes, transverse and
  oblique layers, elastic bands, vessel walls/lumens, sensory and mucus patches
  and eight longitudinal mesovascular channels; not individual capillaries or cells.
- Reference material remains attached to V43's volume-preserving deformation
  law. 45,000 points in nine deformation configurations gave zero material-label
  mismatches and maximum round-trip coordinate error 9.65e-16 m.
- Integrated V44 static spread feet into the legacy body material field, removed
  obsolete plantar geometry, and revised seven final ink feeds to enter the
  recessed reservoirs from the side. 1,519 terminal digit centerline samples,
  357 terminal feed samples and seven reservoirs were checked. No empty or
  ambiguous terminal digit sample; all sampled terminal feed locations matched
  expected ink. These checks do not prove all surrounding walls are clear.
- Eight shunt exchange beds per digit (392 total). The hydraulic resistance of
  the two tapered trunks and digit axial vessels is included. KCL residual
  1.11e-18 m³/s, pressure residual 2.64e-10 Pa, oxygen accounting error
  1.25e-16 mol, store step-halving difference 5.12e-5. Zero driving head yields
  zero flow. The provisional high-activation case depletes some stores. The
  solver peak RSS measured 21.3 MiB in this host after removing its dependency
  on the legacy full-body geometry. This is not a measurement of a simultaneous
  full organism simulation or a mobile device.
- The GLB is 26.2 MB and includes approximately 1.07 million triangles. It is
  intended for external 3D inspection rather than physical integration. The
  offline HTML uses lower-detail procedural drawing and embedded primitives.

## Biological interpretation and limits

Earth octopus arm organization motivates longitudinal, transverse and oblique
muscle fields, an axial nerve cord and intramuscular connections. See Kier &
Smith (1985), *Tongues, tentacles and trunks: the biomechanics of movement in
muscular-hydrostats*, and anatomical studies of octopus arm musculature and
nervous tissue. This does not imply the fictional organism has those dimensions,
material laws, pressure levels, oxygen demand, or exactly those organs.

The large closed bundle remains an incompressible geometric construction;
force-controlled closure, fatigue, vessel deformation/occlusion in dynamics,
vascular branching from primary limb to all digit channels, active gait stability,
and dynamic routing of the ink duct at the moving attachment remain future work.
The legacy respiratory, neural, digestive, hydraulic and vocal systems remain
available but have not all been recalibrated or jointly simulated. The rest-pose
attachment audit is not a full validation of their interactions.

Agent skill repository manifest v0.1.51: simulation-engine-design,
simulation-validation, implementation-verification, iterative-optimization
(v0.1.0 draft). Consulted and applied to model staging, regression, error
accounting and dependency simplification. No claim of external empirical
validation.
