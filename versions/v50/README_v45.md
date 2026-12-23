# Heptapod Genesis – V45

V45 is the continuation of the V44 speculative seven-radial organism, with a
new **local** deformable plantar vascular module. It retains all V44 and earlier
systems and original model assumptions. It does not claim that the new components
are already integrated into a dynamically deforming whole-body mesh.

## Viewers and models

- Open viewer45.html offline: projected actual Python-derived 3D routes,
  seven terminal surfaces, support sectors, ink reservoir, 108 precomputed
  vascular scenarios, independent digit flow/pressure/area readouts and the
  whole-organism oxygen-stage comparison. The mixed pose has individually
  varying digit closure, stretch and flattening. Precomputed cases are not a
  continuous real-time nonlinear solve in the browser.
- viewer44.html remains the complete inherited static organ atlas.
- models45/ includes spread, half-closed and sealed GLB cutaways. Each model
  has 79 named mesh nodes and 117,552 triangles. The GLBs are overlapping
  component surfaces, not boolean-unioned FEM meshes. Axial lumens are sampled
  directly from the deformed reference domain. Branches/rings have circular
  swept lumen geometry; their rendered dimensions are not pressure-deformed.
  Skin surfaces can be hidden in a GLB tool that exposes mesh nodes.

## Reproduce

Python 3.10+ and NumPy; Pillow for inherited exports. Work in the package root.

```bash
python -m pip install -r requirements.txt
python sweep45.py
python anatomy45.py
python verify45.py
python physiology45.py
python viewer45.py
node test_viewer45.mjs
python export45.py
```

All stages separate, no simultaneous dense 3D grids. V44's stages remain in
README_v44.md and README_v43.md; all previous assets and reports preserved.

## Anatomy and mathematics

Each foot receives two distinct vascular ring manifolds, each with seven
spokes and seven flexible branches feeding the deformable digit lumens.
The distal root position and tangent are evaluated from the V44 material map,
so branch endpoints remain attached throughout the modeled pose range.
Each arterial and venous ring uses the V44 primary-limb inlet/return anchor;
the two networks are physically distinct. Venous and arterial geometry use
separate dorsal heights and radii. Branch endpoints and axial vessel starts
matched in all 336 randomized checks.

The ring system is a connected hydraulic graph, not seven independently
prescribed pressure sources. Each digit has two tapered axial vessels and
eight shunt exchange beds, retaining 392 beds across the organism. Equivalent
elliptical cross-sections are measured from mapped lumen boundary samples, then
used in laminar resistance approximations. The per-digit 16-node resistor
ladder is condensed to a two-terminal admittance. The remaining 14-node ring
system solves arterial and venous pressures simultaneously; a separate
28-node uncondensed connector oracle verified the reduction to about 1.26e-9 Pa.
This oracle keeps each 16-node ladder condensed; it is not a full CFD oracle.
A fixed-point pressure/area law applies to the connector branches. It has
provisional arterial/venous minimum area fractions of 55% and 12%, respectively.
It is an exploratory phenomenological collapse curve, not a measured vascular
wall constitutive law. No vascular pulses, pressure wave propagation, or
blood viscosity dependence on shear are solved.

### Fixed load-bearing partition

Original solid support ring obstructed the branches. A soft dorsal cuff
extends from z=.21 to .258 m in the existing foot coordinate system.
Seven fixed radial fascia passages between load-bearing sectors are installed
with half-width .038 m; the smallest tested clear half-width in the tuning
grid was .036 m. A shallow outer-rim upper-cartilage transition preserves
the main cushioning layer and avoids pinching a flattened root. The proposed
geometry is a static collar, not a per-pose deletion of rigid tissue.
It preserves 61.29% of the original bone-like collar cross-sectional area
and 54.54% of the dorsal plate area. Load paths need FE stress, fatigue and
buckling validation. An axial series-spring sensitivity calculation using
V44's assumed bone modulus predicts ~0.581 mm compression at 7 kN and
17.419 mm central clearance, but does **not** account for stress concentrations,
cartilage transition effects, shear or structural failure.

Installed design: 199,056 tuning surface samples; 91,872 independent mixed
pose samples; 76,560 new deterministic intermediate pose samples; 53,592
samples on seven radial primary-foot attachment orientations. Zero sampled
rigid contacts, ink-core contacts, exterior-hub samples and opposite-network
contacts in these four final batches (421,080 total). This is a finite
surface-sampling test; continuous clearance, same-network non-junction
overlaps, and load or terrain combinations remain unverified. Local material
field also checked 1,914 route centerline samples over three poses with
zero mismatches. It does not silently overwrite protected structures.

## Peripheral physiological stage

The original V44 oxygen-demand hypothesis caused continued store depletion
during the resting/recovery stages. V45 preserves this negative result.
A separate candidate low-demand factor (0.177 relative to V44's basal demand)
is derived mathematically from the reference resting workload and a requested
65% minimum equilibrium store. This target is an engineering choice, not
biological evidence. Both variants are simulated over 22 seconds with staged
rest, grip, sealing and recovery. Oxygen storage is persistent and bounded,
with exact refill substeps and split consumption, cumulative delivered,
returned, consumed, and unmet quantities. Checkpoints retain all 392 stores
and their conservation ledger. The phase controls are prescribed, not force
or neuron generated.

## Verification and limitations

- 24 random pressure scenarios; 336 exact endpoint checks.
- Maximum flow conservation residual 6.36e-17 m^3/s; maximum connector
  oracle difference 1.26e-9 Pa; maximum 40 fixed-point iterations in the
  tested scenarios; zero driving head gives zero flow.
- Occlusion of a single arterial ring edge retains positive flow in all
  seven digits. This is a topological collateral-flow scenario, not an
  injury prediction.
- Oxygen timestep halving difference ~5.2e-9 in normalized store fraction.
  Conservation errors are of order 1e-15 mol. No real organism measurements
  exist. All physiology and material parameters remain provisional.
- Verification peak RAM approximately 30 MiB, oxygen staged solver about
  24 MiB on the execution host, not a mobile or complete coupled-system benchmark.
- 108 viewer configurations tested in a JS mock DOM/Canvas runtime; actual
  browser visual rendering and Android performance are not verified.
- Dynamic primary-limb/body movement, terrain, true vessel-wall buckling,
  nerve and lymph branch routing, active contractile mechanics, detailed
  microscopic capillary geometry, and the 54 inherited V44 trunk/legacy outlet
  flags remain unresolved. V45 restores directional topological connections
  and a sampled local material field; a new full-body motion-capable union
  is not delivered.

Persistent skills consulted from jerrecode/ai-agent-skills manifest v0.1.51:
simulation-engine-design, simulation-validation, implementation-verification,
iterative-optimization (all v0.1.0, draft). Used for solver design, validation
boundaries, independent numerical oracle, regression and geometry tuning.
