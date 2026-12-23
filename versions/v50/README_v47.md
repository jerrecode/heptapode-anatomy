# Heptapod Genesis — V47 whole-organism integration and internal organ development

## 1. Scope and results

V47 consolidates the latest V45 plantar blood networks and segmented load
collar, V46 individually controlled digits and mapped neuromuscular fibers,
the retained V44 trunk and appendage anatomy, plus a replacement digestive,
respiratory and vocal atlas. The primary limb roots remain fixed;
the whole-model GLB is a **static spread/reference pose**, while the query
and replay can consume recorded V46 controls. This original speculative
organism is not an empirically validated biological system.

- 9,370 body primitives, 919 newly named organ items, 257 directed graph
  edges. 241 digestive, 623 respiratory, 55 vocal items.
- Seven independently addressed feet and 49 individually controlled digits.
  Each foot has a protected central ink chamber and 7 radial digits.
- V46 147 coordinate / 294 antagonistic actuator channels and 313 mapped
  representative neuro-musculoskeletal paths per digit retained.
- One whole-body GLB with 972 nodes and 958 mesh instances. Shared mesh
  buffers avoid replicating the foot assets seven times. 3,893,700 visible
  triangles across all instances; 911,340 unique referenced triangles.
  Static outer mantle/limb shells are named and hideable for cutaways.
- A rotatable offline HTML anatomy explorer built from named organ paths,
  body outline, and four actual V46 digit endpoint states. This Canvas
  projection uses representative digit centrelines, not the high-poly GLB.
  Individual organ controls, fluid-only mode, gut and respiratory timeline,
  and embedded original 9-second WAV.
- 89 known open requirements (13 P0, 69 P1, 7 P2), with acceptance criteria
  and exact retained conduit flags in TODO47.md and TODO47.json.

## 2. Anatomy and rationale

The lower central mantle contains a basal oral opening, esophagus, crop,
muscular stomach, pylorus, sorting caecum, seven secretory lobules connected
to the caecum, three-turn folded absorptive intestine, rectal channel, and
distinct side outlet. This follows the broad alimentary organization of
cephalopod analogues rather than making seven independent whole digestive
tracts. The helical intestine centerline is 2.65648 m; the simple tube
capacity estimate is 7.511 L (not exact boolean union). 26 representative circular wall bands, eight longitudinal paths,
mucosal fold projections, and paired mesenteric collector paths detail
the wall. The collector connections to systemic circulation remain open.
The 18 transport compartments include 12 intestinal cells. Organ volume
and length are provisional, diet unknown, and a longer intestine or
additional compartments should be tested for different diets.

The middle-to-upper mantle contains seven paired active bellows, seven
gas-exchange territories with 12 mesoscopic gas channels and 12 paired
blood channels per territory, circumferential contractile bands, valve
leaflet proxies, mucosa, separate intake and exhaust ports, pulmonary
venous-feed pumps and arterial return pathways. Two antiphase bellows
actively drive and draw gas through an ideal one-way exchange network.
Bird lung/air-sac separation supplies a functional analogy for this
original architecture, not a claim that birds have the same valves or
seven circuits. The gas channels are macroscopic representative
aggregates; their dimensions are not real microscopic diffusion barriers.
The blood graph joins the retained circulation geometrically; the gas
exchange stage does not yet solve the blood pumps/oxygen transport loop.

Post-exchange bellows feed a shared upper-mantle voice header, separate
from the brain and digestive tract. Two oscillator pairs, tensioners,
tendons, two differently sized compliant resonating cavities with necks,
cartilage impact reed, elastic cushion, and side outlet are represented.
Voice gas flow is currently a controlled split of exhaled air, not a
fully resolved pressure network through the header. Simulated source:
two airflow-dependent nonlinear self-excited oscillators, compliant
impact nonlinearity proxy, two damped cavity modes computed from neck
and volume geometry. Calculated resonance estimates 77.53 and 97.40 Hz.
This is newly synthesized sound, not reconstruction of any film/audio.
No absolute SPL or empirical acoustic material calibration.

All modeled fluid pathways have physical primitive paths and logical
interfaces, but **logical connectivity is not full mechanical patency**.
The outer surfaces intentionally overlap at junctions. Three-dimensional
raw clearance is only sampled. The 17 ports are explicit static lumen
carves inside the mantle; outside duct sample points correspond to the
intentional port extension. Actual valve axes/leaf motions and true
sphincters are not solved. Most inherited anatomy (sensory, excretory,
reproductive, hydraulic, neural, skeletal, muscle, immune, endocrine)
is retained but not newly simulated.

## 3. Numerical stages

Separate processes preserve the low-memory architecture. V46 mechanics
uses its own motor/oxygen checkpoints; V47 organ stages are a next step
toward shared physiology, not simultaneous coupled biomechanics.

### Digestive stage

Conservative well-mixed finite volume cells with four mass components:
water, convertible substrate, dissolved nutrient, indigestible residue.
Directed gated transit using positive timestep-integrated transfer
fractions and receiver capacity. First-order hydrolysis, water/nutrient
absorption and internal finite secretion pool. All component transfers
carry the donor composition and receiver mass capacities.

360 s nominal test (illustrative 0.56 kg meal with 0.8 kg separate
secretion water pool): 146.875 g dissolved nutrient absorbed, 256.264 g
water absorbed, 112.742 g excreted mixture, maximum whole-ledger mass
residual 3.11e-15 kg. Time step .10 -> .05 s: absorbed nutrient delta
0.039 g, excreted mass delta 0.554 g. Empty-food and 12x meal stress
cases pass nonnegativity/capacity and conservation; large meal reaches
99.90% fill in one compartment. Digestion coefficients are illustrative
and not species-specific measurements. No full chemistry, bolus
mechanics or metabolic budget.

### Respiratory stage

Three gas cells per radial territory, isothermal ideal gas relation
P=nRT/V, phase-shifted active bellows volume constraints, one-way
linearized pressure conductance capped by donor stock. Atmosphere at
101325 Pa, 310 K model gas; mixed-venous equivalent exchange
fractions assumed. Geometry-derived bellows nominal gas volumes
5.409 L each; local exchange gas volume estimate 0.216 L (sum of
channel geometry times 0.70 to estimate shared manifold overlap, not
exact union). Oxygen leaves and carbon dioxide enters according to
separate species ledgers, provisional exchange coefficient and 0.8
CO2/O2 ratio. Exhaust divides into normal outlet and gated vocal
header route. The 18 s run peaks at 12.898 L/s aggregate exchange
flow, takes up 10.510 mmol O2, releases 8.408 mmol CO2, gas species
balance residual 1.42e-14 mol. Maximum gauge magnitude 15.14 kPa
requires structural/physiological justification, not biological evidence.
Step .001 -> .0005 s: O2 delta 6.57e-8 mol, maximum emitted species
delta 6.08e-5 mol. Voice-disabled and zero-mechanical-drive boundary
tests pass. No systemic perfusion or breathing work/thermal ledger.

### Voice stage

Use actual respiratory flow over seconds 5–14 as forcing. Pressure/flow
proxy drives two variable-stiffness nonlinear oscillators, negative
damping above onset, and soft impact term; resonators are Helmholtz
frequency estimates with simplified loss and acoustic response.
16 kHz, 9 s mono PCM; normalized peak 0.85, RMS 0.227. 32 kHz
comparison changes RMS by 0.000506, strongest spectral peak changes
5.56 Hz (near competing peaks, not fully spectrally converged).
No physical pressure field, radiated SPL or tissue impact model.
Audio player is embedded in HTML; waveform exported as voice47.wav.

## 4. Verification

- 13,236 inside-mantle new lumen-centerline samples: zero incorrect
  material labels. Seven respiratory flow graphs, seven pulmonary
  source/return graphs, seven vocal feed routes and gut mouth-to-anus
  graph reach intended destinations.
- 220,694 new wall/centre audit samples (sum of detailed report rows:
  see packing47_report.json). 564 sampled contacts against retained
  anatomy are deliberate blood-to-blood pulmonary junctions. Zero
  unexpected retained-primitive sampled conflicts; zero sampled
  raw incompatible *new fluid lumen* pairs. Not a complete continuous
  wall-wall clearance guarantee. Outside samples at mouth and
  exterior airway/gut/voice tubes are designated port extensions.
- 1,029 digit centerline ownership samples, all assigned to the correct
  foot; seven ink reservoirs identified; 4,466 new plantar ring/feed/
  branch centerline points, zero incorrect labels. Whole-body accelerated
  material field vs reference: 3,000 points, zero discrepancies.
- 993 retained legacy conduit tubes, 44,685 cross-section samples,
  244 mismatches in 22 tubes (8 blood, 12 hydraulic, 2 urinary).
  Compared to 54 V44 flags: 15 superseded by respiratory/vocal redesign,
  7 superseded by the new plantar/ink outlet, 10 retained flags
  now clear in this sampled check, 22 still open. No new retained flags.
  A V47 integration bug initially flagged 14 distal ink ducts after
  hub overlay; fixed by restoring last supply segments only in
  permitted soft tissue. All 209 retained ink segments pass.
- V46 and V45 verification rerun independently and pass.
- GLB header, buffer lengths and referencing validated; viewer tests
  executed 20 view cases and 72,056 recorded Canvas draw calls in
  a mocked DOM; native Android browser rendering/audio not verified.
- Physiological process peak 26.61 MiB, whole body GLB export peak
  132.52 MiB on the execution host. GPU/browser memory and target Termux
  device performance not measured. Run in separate processes.
- Inherited V46 report retained. No claim of whole-body dynamics,
  empirical biology or complete continuous collision-free anatomy.

## 5. Reproduction

Python 3.10+ and NumPy, Pillow (older export modules).
Node optional, required only for mock viewer test. No network necessary.
Run stages independently to avoid accumulating working sets:

```bash
python -m pip install -r requirements.txt
python run47.py atlas
python run47.py audit
python run47.py organs
python run47.py view --node
python run47.py prior
# Alternatively all stages sequentially:
python run47.py all --node
```

All prior sources, archives and models are retained in the package.
Files: models47/whole_body.glb, viewer47.html, voice47.wav, organs47.json,
physiology47_trace.json, physiology47_report.json, voice47_report.json,
packing47_report.json, assembly47_report.json, verification47.json,
legacy47_report.json, export47_report.json, viewer47_report.json,
TODO47.md and TODO47.json. Historical model versions in archive and
README_v43-46 are not regenerated by V47 runner.

## 6. References and provenance

Biological analogues (not validation data for this fictitious organism):
- FAO, Cephalopods of the World, alimentary anatomy overview:
  https://www.fao.org/4/i3489e/i3489e.pdf
- Functional Histology: The Tissues of Common Coleoid Cephalopods:
  https://link.springer.com/chapter/10.1007/978-3-030-11330-8_4
- Maina, 2022, Perspectives on the Structure and Function of the Avian
  Respiratory System: https://doi.org/10.3389/fanim.2022.851574
- The geometric and numerical parameters are independent speculative
  design assumptions. No actual animal-specific scaling/calibration
  dataset was used.

Authorized repository jerrecode/ai-agent-skills, manifest v0.1.51:
requirements-engineering, software-architecture, simulation-engine-design,
simulation-validation and implementation-verification, all v0.1.0 draft
instructional skills, retrieved and applied. They are not independent
validation tools.
