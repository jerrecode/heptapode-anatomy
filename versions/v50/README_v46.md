# Heptapod Genesis – V46

Continuation of the original speculative seven-radial organism. V46 adds a
local force-driven neuromuscular system for all 49 terminal digits, retaining
the V45 plantar blood networks, ink reservoirs, all prior anatomy and viewers.
Primary limb roots remain fixed during the staged experiment. Neither the
mechanical parameters nor the tissue properties have been empirically validated.

## Quick start

Python 3.10+ and NumPy; Pillow for inherited exports. Work in the package root.

```bash
python -m pip install -r requirements.txt
python fibers46.py
python simulate46.py
python verify46.py
python verify_coupling46.py
python audit46.py
python viewer46.py
node test_viewer46.mjs
python export46.py
# Backward-compatible V45 regression
python verify45.py
```

Open viewer46.html in a browser with JavaScript enabled: selectable foot and
digit, 36 actual simulation snapshots, play/pause, rotatable mapped tracks,
muscle/nerve/tendon visibility, quantitative muscle tension, force, perfusion,
oxygen reserve and state history. This is a deterministic replay, not an
on-the-fly mechanical solver. The two older complete viewers are preserved.
models46/ contains two named-layer GLB cutaways for spread and sealed states.
Hide digit skin mesh nodes to see internal tracks.

## Motor mechanics

Every digit has 3 generalized coordinates q=(closure, ln stretch, ln flatten
command), 6 antagonist tension channels, an activation state per channel,
and local proprioceptive and contact-feedback states. All 147 generalized
coordinates and 294 actuator channels are independently updateable. Muscle
groups are effective, lumped actuators—not anatomical one-to-one mappings to
the displayed fascicles. Geometry uses the V43/V44 material transformation.
The flattening command is blended out by that geometry during complete seal.

Actuator route lengths L_i(q) are parameterized (closure: affine moment arm;
stretch and flatten: opposing exponential routes). Active tension is an
assumed constant-tension plateau F_active = F_max * activation * capacity;
series passive tension is K_eff * max(L-L_slack,0), with K_eff the series
combination of muscle/tendon spring stiffnesses. Tendon extension F/K_t
and remaining muscle length are calculated, with a provisional tendon slack
length. This is not a measured Hill muscle model; active force-velocity,
fiber-level shortening and nonlinear viscoelasticity remain unsolved.

Generalized force by virtual work Q = -sum(F_i*dL_i/dq) - K_struct*q
plus unilateral contact reaction. The local object model is a 22 kN/m
compliant stop at a prescribed closure coordinate, measured through a
0.105 m effective contact lever. It is not a 3D terrain or contact-patch
solver. The eight axial pressure regions use a normalized distal-weighted
distribution and assumed patch areas. Local pressure signals and force
are delayed by first-order sensory kinetics. A PI position/force controller,
antiwindup, antagonist coactivation and an overload reflex command muscles;
activation has a 90 ms time constant. No true neural action potentials,
synapses, conduction delay or central learning are solved.

Backward Euler integrates overdamped generalized dynamics, with control
limits projected to the admissible box. The frozen-activation potential
is convex and separable: structural spring, contact spring, passive tension
spring, and active tension times route length. Seven safeguarded Newton
iterations accelerate the solve, and monotone coordinate-wise bisection
is a fallback. Independent tests compare Newton against a 32-iteration
bisection oracle, check gradients by finite differences and fixed-activation
energy dissipation. Gross signed active mechanical work is not a metabolic
energy budget. The energy verification excludes the ideal seal projection.

A coordinated seal command delays complete closure until the seven
length controls align within 0.001 log-length units. A final closure reflex
drives the local end-stops only without external contact or grip commands.
Once all seven closure coordinates equal one, a common-extension projection
models an ideal bundle constraint; it is not proven mechanical adhesion or
a continuous contact solver. It ensures exact common lengths for the
inherited analytical closed-foot geometry. All seven simulated feet achieve
this state. Local closure, length and flattening remain independent in the
unlatched mode. Independent control was verified on one selected digit.

## Mapped tissue tracks and logical nervous system

Existing V44 tissue labels support representative longitudinal, transverse,
helical, tendon-like, elastin-rich and central/peripheral nerve centerlines.
Per digit: 8 longitudinal, 64 transverse, 224 oblique tracks (including
split opposite-hand fascicles trimmed at incompatible material labels),
8 elastic bands, 4 tendons, 4 peripheral nerves, 1 axial nerve.
These 313 paths plus up to 48 sensory ganglion markers per digit are mapped
through the material deformation; paths are representative centerlines,
not individual histological fibers. GLB display tube widths and
between-sample intersections are not certified.

A directed logical graph defines one central command node, seven foot
ganglia, 49 digital ganglia, 294 motor channels, 392 tactile regions and 147
proprioceptive channels (890 nodes and 945 directed edges). Each sensory
channel has a path to central command and each motor channel is reachable
from it. The controller executes local state feedback directly; the
graph is a logical connectivity export, not a fully simulated or physically
routed peripheral nerve junction network. Actual proximal nerve/lymphatic
routing through the V45 hub remains unresolved.

## Partitioned physiology

0.5-second mechanical blocks run with vascular and oxygen state held fixed;
mean activation/pressure drives the next V45 quasi-steady flow solve, then
the conservative oxygen integrator advances. A backward-compatible V45
solver change accepts independent digit external pressure arrays as well
as scalar pressure. Pressure passed from motor contact excludes V45's
existing activation-related pressure term to avoid duplication. Candidate
oxygen demand is inherited from V45's calibrated low-demand sensitivity
case, not an empirical metabolic estimate. A bounded linear capacity
response reduces active tension at low oxygen reserve. Oxygen state is
persistent across blocks and motor/oxygen checkpoints can be restored.
This is sequential staggered coupling, not simultaneous deforming-fluid
and full-body mechanics. All other systems remain available in the inherited
stages and are not solved simultaneously.

The full 18-second experiment: approach 3 s, grip 6 s, release 3 s, seal
6 s. Six digits per foot grip varied compliant stop targets of 180–450 N;
the remaining digit per foot is free. The hold endpoint mean force tracking
error is ~0.86 N, with zero free-digit force. Release clears contact;
all 7 feet reach geometric seal with synchronized lengths. Oxygen remains
near the inherited low-demand equilibrium. Low oxygen capacity sensitivity
produces substantially reduced contact force, without inventing tissue
damage predictions. A separate shorter low-oxygen refinement compares 0.5
and 0.25 s coupling intervals. In the 4 s sensitivity run, the maximum
coordinate change was 0.000707, contact-force change 1.63 N, and oxygen
reserve fraction change 0.0000623. This is not a full convergence proof.

## Checks and boundaries

- 120 random solver cases (17,640 coordinate cases), gradient validation,
  independent oracle and energy inequality; no positive fixed-activation
  energy inequality violation detected. Mechanical step-halving test over
  the prescribed sequence, and timed comparison against bisection (4.11×
in the final host benchmark, 3.89× in the first). The step-halving test
changed maximum force by 0.0241 N.
- 22,685 mapped tissue point checks in five digit poses, zero label
  mismatches. Round-trip coordinate error 3.33e-16 m.
- 28 actual motor end-stage foot configurations, 214,368 vascular outer-wall
  samples, zero sampled rigid, ink-core, exterior-hub or opposite-network
  contacts. These are endpoint tests, not continuously swept clearance.
- V45 fluid and oxygen conservation monitored. Sequence peak RAM about
  30 MiB on this execution environment, not a complete mobile benchmark.
- JS mock DOM/Canvas executed 49 digit selections and all 36 timeline frames.
  100 independent Python/JS geometry points agreed within 1e-6 m.
  Actual browser visual rendering and Android performance not verified.
- GLB output 56 grouped mesh nodes and 390,964 triangles per foot cutaway.
  Named display meshes are overlapping surfaces, not watertight FEM meshes.
- Previous 54 inherited V44 trunk/legacy outlet flags are still open.
  Primary limb dynamics, global gait, force-driven flat terrain conformation,
  fatigue, pressure pulses and true vascular compression by local tissue,
  detailed neural branching, physical collar stress/strain and full organ
  coupling remain incomplete. No claims of biological validation.

Exact metrics are in verification46.json, simulation46_report.json,
coupling46_report.json, fibers46_report.json, audit46_report.json,
viewer46_report.json and export46_report.json.

Persistent repo manifest v0.1.51: simulation-engine-design,
simulation-validation, implementation-verification, iterative-optimization
(all v0.1.0 draft). Consulted and applied for governing equations, numerical
oracle, independent tests, measured optimization and explicit limitations.
