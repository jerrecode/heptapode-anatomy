# Heptapod Genesis – V43

A speculative, original seven-radial organism engineering prototype. All lengths are SI metres; pressure is Pa; load is N. The proposed Earth-like tissue properties, 10,000 kg body mass and 4.9 m/s² gravity are working assumptions, not measured alien physiology.

## Quick start (Linux / Termux)

Python 3.10+ and NumPy 2.x; Pillow for image exports. Install the requirements if missing. The standard library GLB exporter needs no external 3D framework.

```bash
python -m pip install -r requirements.txt
python verify43.py
python verify_routes43.py
python audit_body43.py
python run_stage.py geometry --model-dir models43
python run_stage.py support --output support_state.json
python run_stage.py ink --input support_state.json --output ink_state.json
python run_stage.py locomotion --output limb_state.json
```

The runner activates only one stage at a time; the locomotion model freezes the body/root and does not advance the organ dynamics. State handoff from support to ink uses loads in JSON. No simultaneously allocated whole-body dense grid. Full numerical state transfer between deforming organs and locomotion is not implemented.

## Contents

- `foot43.py`: analytic swept muscular-hydrostat solid, seven independent digit domains, tissue field, shape inverse, terrain-conforming sole, recessed local ink chamber, load bypass, static support solver and lumped ink transport.
- `control43.py`: 49 independently addressable motor states; coordinated full sealing; optional conservative inter-foot overlap rejection.
- `export43.py` and `models43/`: four GLB poses and two sampled material sections. GLBs are local foot models, not the complete organism or an animation rig. The hub is shown as an anatomy cutaway; the reservoir surface and lumen are separate nested meshes.
- `coupled.py`: seven independently commanded fixed-root planar multibody chains; compliant joints and tendon model.
- `hybrid.py`, `central_routes.json`, `pressure.py`: repaired historical trunk ink routes and physiology. These retain the historical foot geometry, not the V43 terminal digit solid.
- `verify43.py`, `verify_routes43.py`, `audit_body43.py`: reproducible new checks.
- `audit/`: regression receipts, historic physics results, model structural checks and stage outputs.
- `archive/`: immutable V5, V6, V11, V13, V15–V18, V41, V42 ZIP reference copies. The original older organ GLBs and source are preserved in V5/V6. Unpack individual archives only as needed; old code versions have conflicting module names and must be run independently.

## Technical limits

Read AUDIT.md. V43 terminal geometry is independent of historical anatomy; attaching and rerouting all vascular, neural and hydraulic pathways through a deforming complete body remains unresolved. The 3D map is volume preserving kinematics, not a fully solved muscle continuum. The terrain is a single-valued height field; vertical walls and overhangs require a new contact solver. Do not equate ideal seal and valve conditions with physiological validation.
