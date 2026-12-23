# Heptapod Genesis V43 – audit, optimization and verification

## 1. Scope and evidence

This is a numerical engineering audit, not a biological validation. We retrieved V42 and V41, the original V5/V6 organ assets, V11 and V13/V15/V16/V17/V18 archives. V42 contains 28 Python modules, but none of the earlier GLB assets. Several independent historical geometries coexist under the same module names. Original archives are bundled unchanged so the missing older work is not lost.

Executed: all 28 inherited V42 Python entry points before and after the fixes (28/28 and 28/28 completed; some entry points only import/build data rather than assert correctness); all 11 V18 entry points (11/11 completed); V11 model section export at 96 px; V6 circulation/joint/breath/membrane numerical demos. Structural GLB checks covered 27 historical meshes files plus 4 current GLB files. V5/V6 full mesh regeneration was not executed: trimesh was not installed. V13/V15/V16/V17/V41 archives are retained as references; their distinct old entry points were not individually rerun from every archive. Historical V1–V4 and intervening versions not separately materialized are not independently certified.

Baseline peak process RSS 75.320 MiB (tendon optimization). After fixes: 74.879 MiB; V43 numerical verification 54.93 MiB. Runtime timings are machine- and workload-dependent; no Android device benchmark or OS-wide peak measurement was performed. Running only one stage at a time avoids accumulating full-system working sets.

## 2. Important discoveries and fixes

| Finding | Baseline | V43 result |
|---|---|---|
| Stale spatial index after importing foot after engine | 6 mismatches in a 1,000-point check | 0 disagreements at each of four 10,000-point checks |
| Central ink gland/storage located inside feeding esophagus | 35 protected centerline conflicts in earlier coarse audit | relocated storage/gland, rerouted all branches |
| Limb root outer duct wall intersected bone | 112 points in denser intermediate audit | 0 conflicts in final 129,402 centerline/outer-wall samples |
| Central gland and storage packing | not audited | 0 overlaps in 100,000 sampled interior locations against other defined non-ink primitives |
| V42 morph | only transverse, approximate area map | continuous 3D analytic area-coordinate transform with inverse |
| Closed posture | incompatible representations | one 7-sector bundle with digits pointing distally away from limb |
| Limb actuation | coupled.py identical scalar commands across legs | seven separate command vectors |
| Import-side effects | optimize_section computed and wrote reports on import | moved to explicit main; joint labels now reject stations outside [0,1] |
| Ink capacities | hardcoded/mismatched in earlier independent demo | V43 capacity derived from chamber geometry; central storage 1.801 L; use new stage runner |
| Inter-foot extension | no guard | conservative pairwise XY broad-phase screen, optional rejection |

The axial ink storage was moved laterally to (0.225, 0.040, 2.965) m and reduced to fit beside the feeding tube. Central synthesis, one-way branch filling and a local pressurized reservoir at each foot remain the selected hypothesis. The central organ is intentionally somewhat asymmetric while its seven terminal outlets are equivalent. Route waypoints were obtained using a padded voxel occupancy screen with 15 mm cells, then simplified and inspected with much denser samples; this is not a continuous clearance proof. The old outlet carve is an intentional exception to the raw engine skin material priority.

## 3. Geometry verification

Analytic construction: the circular and wedge sections have equal area. The area coordinate integrates the circle-sector intersection using exact line/arc area formulas and a safeguarded inverse. Axial stretch is multiplied by reciprocal transverse scale; radial rotation is orientation-preserving; terrain conforming deformation is a vertical shear. Consequently the nonsingular interior volume Jacobian is one analytically. Finite-difference checks approximate this result.

- 117,000 reference points across 78 control configurations.
- Maximum forward/inverse error: 4.51e-16 m.
- Maximum absolute finite-difference determinant error: 6.42e-06.
- Spread sole height-field contact maximum error: 3.42e-09 m (numerical roundoff near tangent).
- Closed interior ownership: 100,000 points; 0 unoccupied; 0 overlapping. Mathematical shared boundaries may have multiple owners, not a material overlap volume.
- Each digit nominal length 0.78 m, root radius 0.105 m, volume 13.260 L. Nominal foot diameter 2.202 m; closed root diameter 0.556 m, tip diameter 0.194 m. Fully closed length coordination is required to maintain the common outline.
- Maximum modeled extended footprint diameter 2.825 m exceeds the 2.317 m adjacent-foot center distance; the broad-phase screen flags probable interference. Digit control cannot ignore physical layout. Independently lifted or repositioned feet can be feasible; exact inter-foot collision is still missing.
- Spread endpoint can conform to a smooth height field; intermediate poses must be lifted off the surface, and do not have a guaranteed nonpenetration solver.

## 4. Optimization

Foot material sampling now uses the angular-domain broad phase plus seam fallback. The full seven-query reference and fast path return identical material, owner and hit arrays at 100,000 points for each tested pose (three repeats per pose). Median speedup:

- closure 0.0: 0.526 s → 0.102 s, 5.17x.
- closure 0.5: 0.561 s → 0.085 s, 6.61x.
- closure 1.0: 0.552 s → 0.073 s, 7.56x.

The legacy spatial hash was also verified against direct implicit queries after each anatomy modification. This is measured relative to the reference, not a new whole-organ speed guarantee. Dense 3D voxel storage is avoided. Caches are bounded; exports can be regenerated instead of loaded together.

## 5. Support and ink

Static support equilibrium was tested for centered mass, shifted center, lifted foot and uneven height. Four cases converged with nonnegative reactions and maximum force/moment residual below 1e-6 in SI units. The new ring geometry uses 0.30 m outer radius, 0.14 m inner radius, 55 mm thickness and nominal E=3 MPa. A recessed local ink chamber is surrounded by a separate cartilage/cushion/load collar. At 98 kN on one modeled foot, ring compression is 8.124 mm and modeled direct core reaction is zero; 9.876 mm clearance remains. Indirect pressure is not zero: at the assumed 0.1% transmission, 1.592 kPa. Less than 1 kPa at 98 kN would require transmission below 0.063% under this model. This coefficient is an unvalidated sensitivity assumption, not measured tissue behavior.

Local V43 reservoir capacity 251.327 mL; closed valve modeled perfectly sealing (zero modeled leakage). No claim that real valves are perfect. Liquid-volume balance error 4.71e-11 mL, maximum emission difference on step halving 0.000612 mL. Refill and emission cannot make volume negative. Mechanical load transfer, fluid pressure, and tissue geometry use the same local hub dimensions; historical body model still uses older terminal reservoirs.

## 6. Remaining whole-body issues (not hidden by passing scripts)

Actual inherited material-field conduit test: 1,231 tubes, 55,395 samples, 1,658 mismatched samples, 222 tubes flagged. Breakdown:

- gas: 15 of 232 tubes; 160 sampled mismatches.
- blood: 181 of 518 tubes; 1038 sampled mismatches.
- hydraulic fluid: 17 of 259 tubes; 315 sampled mismatches.
- urine: 2 of 7 tubes; 12 sampled mismatches.
- digestive contents: 0 of 6 tubes; 0 sampled mismatches.
- ink: 7 of 209 tubes; 133 sampled mismatches.

The seven flagged ink tubes are terminal outlet segments that extend intentionally through the raw skin/outside field; port-aware outlet checks differ from the raw-engine audit. The 181 blood tubes are the highest remaining packing/connectivity priority. Exclusive material priority can mask real raw geometry intersections; successful rendering and connected centerlines do not prove physical patency. V18 independently reported 203 centerline conflict records and 1,760 cross-sectional mismatches even after junction repair.

Other unresolved requirements:
- Whole-body source geometry not fully reconciled with V43 limbs and feet. Legacy V5/V6 combined GLBs contain overlapped solid proxies; distinct old organs and their assets are available but not automatically re-rigged.
- Body mantle is elliptic in horizontal section, so its repeated organ arrangement is sevenfold but exterior is not exactly rotationally sevenfold. A truly sevenfold mantle requires rerouting before replacement.
- 3D musculotendon continuum mechanical force equilibrium and local self-contact during closure, friction, tissue adhesion, all-angle surface contact, and full-body locomotion with finite trunk dynamics are not implemented. Existing multibody solver fixes roots and does not solve whole-body ground reactions.
- Blood, hydraulic/metabolic/thermal transport, digestive peristalsis, gas exchange, phonation and sensory organs are historical geometry or separate lumped demonstrations, not one coupled physiological solver. No live acoustic prediction or biological validation in this iteration.
- Some tendon capacities assume passive support rather than active sustainable muscle; no fatigue/metabolic constraints. Parameter assumptions must be validated or revised.
- Next priority: classify and repair the 181 blood vessels, reconcile new appendage material and duct geometry with body model, then introduce explicit load-coupled multi-body contact and time-scale-separated physiology.

## 7. Reproduction and persistent skills

Run the commands in README. Machine-readable numerical results accompany the sources. The authorized repository manifest 0.1.51 was read. Applied software-architecture, implementation-verification, iterative-optimization and simulation-validation, all 0.1.0 draft instructional skills. These skills are not executable validation engines. No external empirical evidence for this fictional organism exists; numerical verification is separate from validation.
