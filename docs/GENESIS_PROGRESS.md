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

## 62d and 63b local confluence experiment

From repository root after installing the V61 prerequisites run

```bash
python tools/v61/make61.py
python tools/v61/junction63.py
python tools/v61/view63.py
node tools/v61/check63.js
```

Open Genesis-V63-Pelvis.html and select Pelvic junction. The panel loads a 201 cubed uint8 volume on demand. outputs/v63/pelvis.npz uses XYZ order, origin and spacing in metres, tube tables in local mm with outer and inner radii. Labels 0, 1 and 2 mean exterior, aggregate wall and lumen.

The union of swept lumens takes precedence over wall at the three named vessels only. The 1 mm and 2 mm grids connected four probes even after four mm of six-neighbor erosion. Blocking the plane at +60 mm disconnected them. Sampled lumen volumes were 1570.445 and 1576.888 mL. The coarse grid left 108 exterior voxels face-adjacent to lumen versus zero on the fine grid. Use the fine grid only. The erosion test is a discrete check, not an exact inscribed radius.

Node tested 12 combinations plus reopening using mock DOM and canvas. GLES programs linked. Local Chromium launcher lacked its executable. Browser layout and Android memory remain untested. This is a separate local volume. It does not update the global GLB, establish clearance to other tissues, or prove valve function. The original overlap remains open pending stitched interfaces and whole-body re-audit.

## 63b whole-body atlas integration

After the local experiment above, install VTK (tested with 9.3.1) on the build host. From root run

```bash
python tools/v61/integrate63.py
python tools/v61/verify_fusion63.py
sed s/Heptapod-V61/Genesis-V63-Fused/ tools/v61/check61.js | node
sed s/Genesis-V63-Pelvis/Genesis-V63-Fused/ tools/v61/check63.js | node
python tools/v61/shader61.py
```

Open Genesis-V63-Fused.html and select Pelvic veins for the 3D view or Pelvic junction for sections. Nine wall surfaces are replaced in the atlas draw buffers. A 4 mm implicit grid spans the full pelvic ring and both branches. The middle surface represents muscle. The two terminal rims join outer skin to inner lining. Quantization can collapse triangles, so the builder contracts degenerate edges then tests connectivity and directed edge pairing. The exported atlas decoded to 2,352,344 triangles. Welding exact positions across tissue IDs yielded 357,004 closed wall triangles and 4.603 L signed tissue volume. Both GLES programs linked, JS parsed and mock controls passed. No device performance or browser layout test.

Only the viewer geometry is replaced. Contents meshes, valves, peripheral feeders, underlying solver graph and legacy GLB still use inherited geometry. The section experiment uses a finer grid and the same paths locally. Edge pairing does not exclude self-intersection, prove dynamic clearance, or validate flow. Keep the original audit finding pending those checks. Next replace the separate contents meshes and measure neighboring vessel and valve clearances.

## 63b/c conforming pelvic blood domain and static valve fit

Use the previous build sequence through integrate63.py and verify_fusion63.py. The new output is Genesis-V63-Flow.html. Substitute this name for Genesis-V63-Fused.html in both Node checks and run node tools/v61/check_flow63.js. The new presets are Blood volume and Valve seats. Use Reset to restore layer defaults. These are geometry inspection views.

The three contents IDs now share 170447 triangles with the reversed lining and 117 terminal section triangles close the two flux ports for volume measurement. The decoded single connected domain measures 21.73164 L before subtracting valve solids. This is geometric capacity, not extra blood in the metabolic solver. The contents override coincident lining faces while visible.

Before fitting, python tools/v61/blood63.py reported 112 gonadal leaflet vertices and 42 distal radial sinus vertices inside the ring lumen. Valve stations now use fractions 0.42, 0.35 and 0.70 along the reconstructed branches. All three kept original scale. Static leaflet vertex clearance minima were 0.431, 0.062 and 0.072 mm. VTK triangle contact checks against the exported lining and between paired leaflets found zero crossings. A deliberately translated duplicate produced contact. Node mock controls and EGL checks passed. No device or live browser test.

Station names are updated in viewer metadata only. Hinge and sinus wall interfaces, adjacent anatomy, pressure-driven opening and sealing, moving collisions, flow solver, inherited GLB, and whole-body audit remain open. The small clearances are not safety margins.

## 64a experimental pressure replay and moving leaflet checks

After V63 Flow, from root run

```bash
python tools/v61/venous64.py
python tools/v61/move64.py
python tools/v61/view64.py
node tools/v61/check64.js
sed s/Heptapod-V61/Genesis-V64-Valves/ tools/v61/check61.js | node
python tools/v61/shader61.py
```

Open Genesis-V64-Valves.html and choose Valve pulse. Select a station, pause or drag through the cycle. Heart beat also drives the leaflets in whole-body mode. The closeup excludes the sinus for inspection. Static normals remain approximate during motion.

The V64 pump drives a hypothetical pressure boundary with 24% atrial transmission. Constant supply heads feed a gonadal branch and two series radial valves with intermediate compliance. An overdamped aperture response drives a signed orifice flow estimate with finite leakage. No feedback into cardiac volumes, energy or blood chemistry. Aperture is a reduced radius parameter, not directly measured area. This is not a fluid-structure solver.

At 600 samples per 1.9884 s beat, gonadal and distal radial forward volumes were 26.873 and 29.879 mL. Reverse volumes were 0.278 and 0.320 mL compared with 9.475 and 10.040 mL held open. All four volume metrics changed by less than 1% at 1200 samples. The intermediate volume residual was below 1e-10 L. Tests sampled 31 apertures per station with fixed attachment row, positive projected triangle areas, zero detected lining and paired leaflet contacts. No continuous guarantee or hinge, sinus and global interference audit. Mock UI tests covered 1800 samples. Both shader programs linked. Browser, device performance and physiological calibration remain open.

## 64a compliant venous return experiment

From root run python tools/v61/compression64.py and python tools/v61/compression_view64.py after V64 Valves. Run node tools/v61/check_compression64.js. Open Genesis-V64-Compression.html and select Compression.

Optional two-valve branch draws 100 mL initial stock from systemic veins and returns flow to the right atrium. Prescribed external loading over cycles 24–28 drives a standard linear solid pressure response and radius-dependent series resistance. Under sustained 1.5 kPa load (cycles 25–27) average flow fell from 69.42 to 26.74 mL/s. Radius, flow and final stroke changed under 1% at doubled resolution. Peak balance error below 3e-11 L. Reduced model only. The panel replays separate traces, without altering the 3D surfaces, metabolic state or legacy valve trace. Device and browser layout untested.

## 64a radial vein 3 surface replay

After building V64 Compression and retaining V63 Flow, run python tools/v61/radial64.py and node tools/v61/check_radial64.js. Substitute Genesis-V64-Radial for Heptapod-V61 in the shader check. Open Genesis-V64-Radial.html and choose 3D compression.

The four radial layers share a tapered radial displacement around the middle station, normalized by 15.05 mm. The independent panel uses all 3000 recorded samples. Mock controls and both GLES links passed. A quadratic CPU check over the full scalar range gave minimum signed projected area ratio 0.56087. Both valve assemblies lie outside the deformation window. This is local kinematic transfer with fixed shading normals, not a volumetric tissue solve. No global interference, device or live browser certification.

## 64a wall volume correction

After the radial build run python tools/v61/wall64.py and node tools/v61/check_wall64.js. Open Genesis-V64-Wall.html and choose 3D compression. The original shared scale lost up to 4.8374 mL of modeled wall tissue. Equalizing signed swept volume across the lining, muscle interface and outer coat conserves both aggregate band volumes. Radial motion perpendicular to one axis gives quadratic swept volume. Invert the monotone branch separately per interface. Lining and blood retain identical motion.

Across 3000 frames, the CPU swept volume residual was below 2e-13 mL per interface relative to lumen. Rounding outer and muscle gains to float32 alone gave errors under 1e-6 mL. This excludes GPU vertex arithmetic. No sheet crossings detected in 13 sampled states. JS mock replay and reset passed and both shaders linked. Local incompressibility, wall stress, live browser rendering and device performance remain unverified.

## 64a pressure stress diagnostic

After Wall, run python tools/v61/stress64.py and node tools/v61/check_stress64.js. Open Genesis-V64-Stress.html and select 3D compression. The middle station radii follow the mesh-derived gains. Thick-cylinder equilibrium with closed ends gives pressure-only stresses relative to external pressure. Checked integrated hoop load, boundary identities, zero pressure, reversed pressure and invalid radii. All 3000 mocked frames and reset passed. Both GLES programs linked. At 1.5 kPa peak load, 332/1000 frames have negative transmural pressure. Circular geometry is questionable there. Flattening, buckling, active stress, axial tethering and anisotropy remain unresolved. No device or browser layout test.

## 64a oval section experiment

After Wall, run python tools/v61/oval64.py and OPENBLAS_NUM_THREADS=1 python tools/v61/check_oval64.py. Use Genesis-V64-Oval.html for the stress mock and shader checks. The optional shape state relaxes over 90 ms toward a hypothetical bounded response to negative transmural pressure. Reciprocal transverse stretches preserve continuum section area. The equal-area elliptical Poiseuille resistance multiplier cosh(2 eta) acts on the lumped viscous loss only. At 1.5 kPa the sustained outlet mean changed from 26.738 to 21.360 mL/s and refined to 21.355. Shape returned to circular within the recovery test tolerance. CPU replay checked 5325 moving faces over 3000 frames with minimum projected area ratio 0.469. Mock controls and shader linking passed. Circular stresses remain reference values. No full buckling, contact, actual mesh volume revalidation, neighboring clearance, device or live browser tests.

## 64a local contact experiment

After Oval run python tools/v61/pinch64.py, python tools/v61/view_pinch64.py and node tools/v61/check_pinch64.js. Open Genesis-V64-Contact.html and choose Wall contact. This separate replay uses a prescribed gap profile clipped at zero, with slit conductance proportional to the integral of gap cubed relative to the ellipse. The restriction represents 15% of viscous path length with no extra storage. Contact starts at eta 0.35 by assumption. Side channels persist by design. Mean downstream flow during cycles 25–27 at 1.5 and 2 kPa was 11.642 and 5.417 mL/s respectively. Refined values 11.645 and 5.415. Recovery, mass checks, integration refinement, mock controls and shaders passed. No 3D contact, measured threshold, calibrated flow or live browser test.

## 64a partial 3D indentation

After Contact run python tools/v61/collapse64.py, OPENBLAS_NUM_THREADS=1 python tools/v61/check_collapse64.py and node tools/v61/check_pinch3.js. Open Genesis-V64-Pinch.html and select 3D pinch. Full indentation failed projected orientation (minimum -0.078). The shader scales the requested indentation by 0.8, with relative outer and middle factors 0.72 and 0.86. CPU replay checked 5325 moving faces over 3000 frames, minimum projected area ratio 0.13549. Mock controls and both shader links passed. Flow and contact labels still use the full section model. No actual 3D contact, self-intersection proof, tissue-volume guarantee or device verification. Local refinement and contact constraints remain open.

## 64a full-depth local closure

Regenerate Contact via view_pinch64.py before collapse64.py. Use Genesis-V64-Closure.html. Run pinch64.py, check_collapse64.py, check_pinch3.js and check_pinch64.js in tools/v61 from root with Python or Node. A broader indentation profile (Gaussian coefficient 3 instead of 4) allowed removal of the 80 percent display limit. This modeling decision changes the assumed restriction and therefore flow. With 1.5 and 2 kPa peak load, sustained outlet means are 9.063 and 4.290 mL/s respectively. No biological calibration.

CPU replay minimum signed projected area ratio 0.133 over 5325 moving faces and 3000 frames. At the two highest peak deformations, 19 and 36 lining triangle centroids lay strictly within opposing coplanar faces. Evidence of local contact only. No global nonpenetration proof, contact forces, wall volume guarantee or device verification. Both mock suites and shader links passed.

## 64a contact reaction estimate
After Closure run python tools/v61/reaction64.py and node tools/v61/check_reaction64.js. Open Genesis-V64-Reaction.html and choose Wall contact. At 0.02 kPa/mm per wall the 0.75, 1.50 and 2.00 kPa cases peak at 0, 14.76 and 25.66 mN per wall. The 96 × 96 grid agrees with 384 × 384 within 0.1% for peak force. The spring response is unilateral and vanishes on separation. Stiffness is hypothetical. The selector rescales reaction estimates only. The 3D readout uses baseline stiffness. Wall motion remains prescribed and flow feedback is pending.

## 64a radial vein feedback
After Reaction, run python tools/v61/feedback64.py then python tools/v61/view_feedback64.py and node tools/v61/check_feedback64.js. The section selector compares baseline and coupled runs at fixed effective stiffness 0.02 kPa/mm. 3D pinch follows feedback. The earlier Reaction viewer retains the stiffness sweep.
Contact traction from the previous flattening state opposes the pressure driving ovalization. The resulting resistance changes flow, stored volume and subsequent pressure. The 400 mm² footprint is hypothetical. The local slit still has no separate storage or resolved tissue dynamics.
At 2 kPa the outlet change over beats 25–27 was −0.005036, −0.005033 and −0.005032 mL/s at 600, 1200 and 2400 steps per beat. Over beats 22–32 including recovery it was +0.03761, +0.03726 and +0.03710 mL/s. The viewer estimates the latter from 100 samples per beat. These finite windows do not establish steady state.

## 64a shared-pressure storage
After Feedback run python tools/v61/storage64.py, python tools/v61/view_storage64.py and node tools/v61/check_storage64.js. The 100 mL reference branch now assigns 15 mL to a uniform throat with capacity proportional to integrated slit area. Both regions share pressure and strain. Pressure uses the previous shape, resistance uses the updated shape. The existing viscoelastic strain memory remains active. Assumed flattening and recovery constants are 90 and 180 ms. No separate local pressure or axial propagation is solved. The comparison changes both storage and recovery together.

## 64a three pressure zones
After Storage run python tools/v61/segments64.py, python tools/v61/view_segments64.py and node tools/v61/check_segments64.js. The radial vein uses 42.5 / 15 / 42.5 mL nominal compartments with independent viscoelastic memory. Two links have assumed inertance 0.06 kPa s²/L each. Signed internal flux is debited and credited once. The comparison also changes resistance distribution and inertia, so flow differences cannot be attributed solely to pressure separation. The viewer deforms the throat and reports all three pressures. Distributed wave speed remains unverified.
