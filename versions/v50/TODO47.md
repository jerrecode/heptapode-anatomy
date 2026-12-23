# Whole-organism open work register — V47
Status: OPEN unless explicitly noted. This is the known backlog after the V47
sampled geometry audit, code inventory, and staged experiment; no fictional
biology can be proven complete by these engineering tests. P0 = blocks
physically consistent integration; P1 = important anatomy/physiology; P2 =
detail, visualization or performance. IDs remain stable across revisions.
The exact 22 flagged retained conduit names and sample counts are in
`legacy47_report.json` and appended below. All rows have acceptance criteria.

| ID | Priority | System | Remaining task / acceptance criterion |
|---|---|---|---|
| A01 | P0 | Geometry | Resolve all 22 retained conduit flags; repeat 45-point tube cross-section audit with 0 mismatches apart from deliberate verified interfaces. |
| A02 | P0 | Geometry | Certify continuous raw surface packing at all organ junctions, not just sampled lumen centerlines; bounded collision or exact SDF checks. |
| A03 | P0 | Geometry | Replace overlapping primitive display surfaces by verified volumetric tissue interfaces; manifold watertight cavity boundaries and material volumes agree. |
| A04 | P1 | Symmetry | Compare elliptical mantle vs truly seven-radial profile; choose lifestyle-appropriate shape, reroute and retest every organ. |
| A05 | P1 | Geometry | Measure material volume, mass, center of mass and inertia for each region without double-counting overlaps. |
| A06 | P1 | Geometry | Build stable organ-local coordinates and attachment maps, verify continuity as trunk and limbs deform. |
| A07 | P1 | Geometry | Explicitly distinguish support tissue, loose coelomic spaces, organ suspensory mesenteries and pressure barriers. |
| M01 | P0 | Locomotion | Replace fixed roots with complete seven-limb rigid/soft multibody dynamics; validate gravity, force and moment equilibrium. |
| M02 | P0 | Contact | Solve 3D terrain contact for 49 digits with friction, rolling, adhesion and unilateral nonpenetration. |
| M03 | P0 | Closure | Replace idealized seal projection with pressure/contact-based apposition; measure actual gaps and energy cost. |
| M04 | P1 | Gait | Independently controlled steps, stance scheduling, center-of-mass stability, turning, load redistribution and fall recovery. |
| M05 | P1 | Muscle | Hill-like force–length and force–velocity response, shortening-dependent work, fatigue and relaxation. |
| M06 | P1 | Muscle | Map 294 effective channels onto anatomical motor bundles and realistic proximal limb actuators. |
| M07 | P1 | Tendon | Viscoelastic, nonlinear tendon strain/recoil, anchoring and sliding sheaths; bound stress and hysteresis. |
| M08 | P1 | Bone | Cartilage joints, ligaments, bone microstructure, load concentration, failure margins with validated continuum approximation. |
| M09 | P1 | Hydrostat | Distinguish muscle hydrostat volume constraints from gas or incompressible hydraulic cavities; solve controlled pressure, tissue stress and energy. |
| M10 | P1 | Skin | Layered anisotropic skin, dynamic mucus, fold wrinkling, ventable dermal pockets, shear and dehydration. |
| M11 | P1 | Foot | Cushion/collar stress, fatigue, dynamic reservoir isolation and vascular vessel compression under real terrain load. |
| M12 | P1 | Interlimb | Swept inter-foot/inter-digit collision, independent lift and rotation; verify no overlap in gait. |
| I01 | P0 | Ink | Check newly repaired distal feed continuously against protected structures and vessel walls across actual poses. |
| I02 | P1 | Ink | Drive central pigment synthesis with precursor pool, blending, mucus/rheology, energy and replenishment ledger. |
| I03 | P1 | Ink | Dynamic one-way valve mechanics, local muscular reservoir pressure, nozzle shape and wet deposition/jet control. |
| I04 | P1 | Ink | Under load, quantify reservoir pressure leakage sensitivity and shutoff; no direct body weight on ink gland. |
| I05 | P2 | Ink | Model cleaning, clog recovery, seal maintenance and surface pattern formation. |
| C01 | P0 | Blood | Repair 8 flagged retained blood segments (individual list below); exact patency across junctions. |
| C02 | P0 | Blood | Global venous return and arterial distribution graph with connected systemic and pulmonary pumps; check closed-loop mass conservation. |
| C03 | P1 | Blood | Realistic compliance, pulsatile pumps, independently controlled valves and regurgitation. |
| C04 | P1 | Blood | Link pulmonary gas-exchange blood outflow to V45/V46 oxygen reserves, use conserved oxygen and carbon dioxide in both phases. |
| C05 | P1 | Blood | Resolve arterial/venous identities, local mesovascular branching and capillary exchange, avoid artery-vein short circuits. |
| C06 | P1 | Blood | Lymph/interstitial drainage, osmotic fluid exchange, edema and tissue perfusion. |
| C07 | P1 | Blood | Connect intestinal mesenteric collectors to transport and nutrient ledger; no blood/digesta leakage. |
| C08 | P1 | Blood | Circulatory redistribution with exercise and organ demand; quantify whole-body energy/O2 sufficiency. |
| H01 | P0 | Hydraulic | Repair 12 flagged retained hydraulic segments (individual list below). |
| H02 | P1 | Hydraulic | Full closed hydraulic loops, reservoirs, valves, muscle-driven pumps, actuator force, pressure/volume conservation. |
| H03 | P1 | Hydraulic | Compression-driven vessel/duct collapse, separation from ink and blood, rupture and fatigue sensitivity. |
| D01 | P1 | Digestive | Move from illustrative lumen to realistic oral opening, lips, grinding hard structures, food sorting and swallowing with anti-reflux. |
| D02 | P1 | Digestive | Validate continuous esophagus-crop-stomach-pylorus-caecum-intestine-rectum topology with true open interfaces and deforming walls. |
| D03 | P1 | Digestive | Compartment and material-consistent organ mass/volume; eliminate duplicate chamber/duct overlap from capacity estimates. |
| D04 | P1 | Digestive | True anisotropic longitudinal/circular muscle peristalsis with bolus contact, compliance, mixing and sphincter dynamics. |
| D05 | P1 | Digestive | Diet-dependent intestinal length, surface folding, villous/ciliated epithelia, mucus and nutrient absorption kinetics. |
| D06 | P1 | Digestive | Digestive gland microarchitecture, enzyme precursor/recycling, secretory ducts and chemical pH buffering. |
| D07 | P1 | Digestive | Add protein, lipid, carbohydrate and electrolyte mass ledgers; endocrine controls and waste separation. |
| D08 | P1 | Digestive | Intestinal capillary/lymphatic network with verified junctions and transported nutrient delivery. |
| D09 | P1 | Digestive | Distinct anus opening, closure, protective lining and waste transport; verify skin portal segmentation. |
| D10 | P1 | Digestive | Couple digestion, respiration and locomotion through a metabolic energy/oxygen budget; no invented metabolic calibration. |
| R01 | P0 | Respiration | Validate complete raw blood/gas interface with continuous clearance and realistic wall barrier; current mesoscopic channel count is not actual capillary count. |
| R02 | P1 | Respiration | Derive true gas volumes by union of parallel channels/manifolds (current sum corrected by heuristic factor). |
| R03 | P1 | Respiration | Explicit pressure-driven deformable bellows with muscle fibers, diaphragms, elastic return and stress/volume constraints. |
| R04 | P1 | Respiration | Physical inlet/exhaust valve leaflets, finite leakage and inertance; determine flow direction mechanically. |
| R05 | P1 | Respiration | Detailed airway mucus, cilia, mucous membranes, filtering, moisture balance, protective lids and closure reflex. |
| R06 | P1 | Respiration | Source actual gas exchange membrane dimensions, gas composition hypotheses, diffusion and partial-pressure transfer. |
| R07 | P1 | Respiration | Match pulmonary pump geometry to realistic pressure head and conductance; verify actual blood pressure circuit. |
| R08 | P1 | Respiration | Replace atmospheric boundary fixed constants by parameterized external atmosphere and temperature. |
| R09 | P1 | Respiration | Optimize bellows pressure peaks/stroke for stress and active energy; modeled 15 kPa gauge needs anatomical justification. |
| R10 | P1 | Respiration | Simulate apnea, exercise, obstruction, controlled vocal exhalation, and recovery; verify gas balance. |
| V01 | P1 | Vocal | Couple oscillator equations to gas pressure/flow and true variable aperture; refine independent oscillator pairs and phase coupling. |
| V02 | P1 | Vocal | Build nonlinear flexible tissue, paired membranes, tensioners, tendons, cartilage hinges, protective wet mucosa. |
| V03 | P1 | Vocal | Explicit hammer/reed impact and resonating membrane dynamics with compliant contact and impulsive energy. |
| V04 | P1 | Vocal | Thin-walled adjustable resonator chambers, variable neck apertures and realistic acoustic impedance. |
| V05 | P1 | Vocal | Bidirectional acoustic feedback on respiratory/pump pressure and oscillator opening. |
| V06 | P1 | Vocal | Model branched acoustic duct with wave propagation, losses, radiation, directionality and exterior outlet. |
| V07 | P1 | Vocal | Validate spectral convergence and distinguish sound synthesis from acoustic propagation/SPL; improve step-size sensitivity. |
| V08 | P2 | Vocal | Expand original repertoire (bursts, drones, biphonation, subharmonic transitions, rhythmic impacts) using physiological controls. |
| N01 | P1 | Neural | Route central-to-limb and hub nerve bundles continuously, protect from high strain and duct collision. |
| N02 | P1 | Neural | Peripheral neural reflexes, conduction delays, motor recruitment, ganglion organization; go beyond logical graph. |
| N03 | P1 | Neural | Central brain region differentiation, sensory fusion, proprioception and motor planning. |
| N04 | P1 | Neural | Digestive, respiratory, vocal, ink and cardiovascular autonomic regulation with feedback. |
| S01 | P1 | Sensory | Optical chamber/lens/retina arrangement, aperture/lid, fields of view and phototransduction. |
| S02 | P1 | Sensory | Acoustic receptor ears, impedance matching, hammer/ossicle and fluid sensory structure; frequency sensitivity. |
| S03 | P1 | Sensory | Olfactory, taste and pheromone chambers with mucus lining, airflow/fluid sampling and receptor maps. |
| S04 | P1 | Sensory | Infrared receptor thermal isolation, pupil/optics, spatial response and thermal noise. |
| S05 | P1 | Sensory | Distributed plantar touch, stretch and pressure receptors, tissue thresholds and local signal processing. |
| S06 | P2 | Sensory | Vestibular gravity/acceleration sensing, body orientation and balance. |
| E01 | P0 | Excretory | Repair 2 flagged ureter segments; continuous connection and separate urine outlets. |
| E02 | P1 | Excretory | Filtration organs, reabsorption and electrolyte/osmolarity budget, reservoirs and sphincters. |
| E03 | P1 | Excretory | Separate fecal, urinary, ink, respiratory and reproductive routes at exterior. |
| P01 | P1 | Reproductive | Define original life history, gonadal maturation, gamete pathways and reproductive opening(s). |
| P02 | P2 | Reproductive | Model reproductive endocrine control and organ growth with distinct developmental states. |
| G01 | P1 | Endocrine/immune | Define chemical signaling glands, target receptors, stress regulation and systemic transport. |
| G02 | P1 | Endocrine/immune | Immune/lymphatic tissue, barrier repair, infection response and wound regeneration proxies. |
| G03 | P1 | Thermal | Heat generation and transport, skin heat exchange, temperature-dependent physical properties. |
| X01 | P0 | Integration | Replace isolated organ demonstrations with staged checkpoint exchange governed by shared state schema; verify conserved quantities across subsystem boundaries. |
| X02 | P1 | Integration | Develop equivalent organ mechanical surrogate tissues with matched mass, stiffness, damping and volume constraints. |
| X03 | P1 | Integration | Temporal multirate coupling convergence, checkpoint/restart and reproducibility on low-memory devices. |
| X04 | P1 | Integration | Independent numerical oracles, randomized boundary cases and test matrix for all anatomical subsystems. |
| X05 | P1 | Resources | Actual Termux Android peak RSS, disk, run-time and GPU benchmarks at 512 MiB/128 MiB constraints. |
| X06 | P2 | Visualization | Interactive full-body deformation and organ-layer picking on Android; current atlas is a static/projection replay, GLB static spread. |
| X07 | P2 | Visualization | LOD for muscle fibers, vessels and tissues, lazy per-system GPU upload and streaming. |
| X08 | P2 | Documentation | Versioned parameter provenance, uncertainty ranges, anatomy reference schema, asset hashes and regeneration commands. |

## Partial/completed in V47
- Single V47 material query replaces old terminal feet with V45 segmented collars,
  individually controlled V46 digit geometry and mapped neural/muscle tracks.
- Actual V47 whole-body GLB, with shared instanced foot meshes, plus interactive
  atlas from the same geometry and recorded model traces.
- 15 inherited respiratory/acoustic flags superseded by redesigned organ atlas,
  seven legacy ink outlet flags superseded by updated hub/port model, ten
  retained flags clear within the sampled cross-section check. 22 remain open.
- Distal ink supply overlay repaired; all 209 retained ink segments pass the
  sampled check. Still not continuous raw-wall certification.
- New digestive, pulmonary and voice graphs connected; all new lumen
  centerline samples pass. See reports for sampling boundaries.
- Separate staged gut mass transport, active bellows, gas exchange and
  original nonlinear vocal source with reproducible conservation tests.

## Exact retained conduit flags

| Conduit | Expected | Bad of 45 samples | Conflicting labels |
|---|---|---:|---|
| `radial1.ureter.lumen` | urine | 6 | fat: 1, fascia: 5 |
| `radial2.hydraulic0.lumen` | hydraulic fluid | 11 | excretory: 4, urine: 7 |
| `radial2.vein1.lumen` | blood | 12 | reproductive: 3, excretory: 9 |
| `radial2.vein2.lumen` | blood | 11 | reproductive: 11 |
| `radial2.hydraulic1.lumen` | hydraulic fluid | 32 | reproductive: 9, excretory: 22, urine: 1 |
| `radial2.hydraulic2.lumen` | hydraulic fluid | 18 | reproductive: 18 |
| `radial2.artery4.lumen` | blood | 15 | muscle: 15 |
| `radial2.vein3.lumen` | blood | 3 | immune: 3 |
| `radial2.vein4.lumen` | blood | 2 | immune: 2 |
| `radial2.hydraulic3.lumen` | hydraulic fluid | 9 | immune: 9 |
| `radial2.hydraulic4.lumen` | hydraulic fluid | 9 | immune: 9 |
| `radial3.hydraulic1.lumen` | hydraulic fluid | 3 | reproductive: 3 |
| `radial3.hydraulic2.lumen` | hydraulic fluid | 3 | reproductive: 3 |
| `radial5.hydraulic1.lumen` | hydraulic fluid | 22 | excretory: 22 |
| `radial5.hydraulic2.lumen` | hydraulic fluid | 9 | reproductive: 9 |
| `radial5.vein4.lumen` | blood | 14 | muscle: 14 |
| `radial5.ureter.lumen` | urine | 6 | fat: 1, fascia: 5 |
| `radial6.hydraulic0.lumen` | hydraulic fluid | 9 | excretory: 3, urine: 6 |
| `radial6.vein1.lumen` | blood | 8 | reproductive: 6, excretory: 2 |
| `radial6.vein2.lumen` | blood | 10 | reproductive: 10 |
| `radial6.hydraulic1.lumen` | hydraulic fluid | 14 | reproductive: 11, excretory: 3 |
| `radial6.hydraulic2.lumen` | hydraulic fluid | 18 | reproductive: 18 |
