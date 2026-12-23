# Architecture — 0.54.1

This checkpoint preserves the V50 scripts and reference artifacts while
establishing an installable implementation layer for V55.

```text
src/heptapod/
  anatomy/         15 modules: material domains, tapered joints, digit/foot
                   shapes, load-bearing hubs, representative fascicle and neural paths
  mechanics/        5 modules: antagonistic tendons, coupled chains, local joints,
                   muscular-hydrostat and V46 motor state
  physiology/      10 modules: vascular/peripheral oxygen, isolated organ
                   transport, V48 replay, V49 gas/blood, V51 motor feedback, voice
  paths.py         Resource lookup; explicit or checkout-relative defaults
  reintegration.py V54 shared geometry, report and state export
  legacy.py        V50 subprocess stage orchestration
  cli.py           Command line adapter
versions/v50/       Frozen historical code/data; generated artifacts may be refreshed
versions/v54/       Historical report/state + compatibility facade
tests/              Numerical, conservation, import, CLI, legacy parity regressions
outputs/            Default new generated artifacts (ignored by Git)
```

## Design and data ownership

* New model modules use absolute `heptapod.*` imports. There are no package
  `sys.path` modifications or process-wide directory changes. No atlas, trace,
  report or checkpoint is loaded at module import time.
* Existing numeric expressions, units, tissue IDs, coordinate conventions and
  named solver functions are retained; scripts' report-generation and
  visualization entry points are removed from reusable modules. Original
  scripts remain executable without modifying their sibling source files.
* Stateful models own their own state arrays. References to old resource files
  use `heptapod.paths` rather than the calling directory. Existing motor and
  oxygen state serialization takes explicit paths; V54 exports to a dedicated
  output directory by default. The V51 feedback loop remains its historical
  reduced-order model, not connected to the V54 primary-limb solver.
* Resource precedence: an explicit `baseline_dir`, then
  `HEPTAPOD_BASELINE_DIR`, then the installed editable source checkout. A
  standalone wheel can run all resource-free calculations, and needs external
  resources for the data-dependent calculations. There is deliberately no
  silent fallback to the current directory.
* V47 gut and respiration can also receive an already loaded `atlas` object.
  V48 receives trace objects. V49/V51 read their existing input files on
  invocation; V46 coupled simulation accepts a demand scale or loads the
  historical calibration when executed. Voice output is optional via
  `output_path` (rather than a hard-coded filename). `digit44.sections`
  accepts an output directory. `sweep45.sweep` returns the audit data rather
  than writing it as a side effect.
* Legacy V50 stage execution intentionally retains its original relative-file
  conventions within subprocesses. No global mutable baseline anatomy is
  imported into the new package. Legacy stage failures propagate without
  continuing to later stages.

## Regression gate before V55

The packaged implementation must reproduce the historical V54 counts, limb
volume and negative root-clearance diagnostic, not "repair" them in a refactor.
Tests check absolute imports, arbitrary-working-directory entry points,
resource precedence/errors, V45 vascular oracle and 336 ports, V46 120-case
mechanical oracle, 49 independent digits, tendon and service-channel
continuity, taper limits, joint coordinate inversion, mass/energy conservation,
zero-oxygen work boundaries, and packaged-vs-legacy full physiology parity.
Tests run using Python's standard-library unittest; no extra testing
dependency required. See tests/README.md.

## Next migration and anatomical milestones

1. Import and reconcile any missing V53 files separately; do not silently
   replace the V54 mechanically sized limbs with the V53 static envelope.
2. Decouple legacy full-body atlas construction and transport routing from
   mutable globals; define explicit body/organ/transport state interfaces,
   exclusive tissue territories and mesh export inputs.
3. V55: resolve the physically overlapping proximal roots and basal girdle,
   preserving the three-left, three-right, front manipulator topology.
4. Integrate V54 deformation and V43–46 foot mechanics into the shared
   whole-body geometry; check cross-section and 3D contact/volume invariants.
5. Connect dynamic muscle load/energy demand with V51-style physiology and
   circulation through explicit conserved state, while allowing each solver
   to run separately. Follow with constrained organ packing and routing.
6. Re-run the complete historical and new regression suites before exporting an
   updated whole-body viewer.

Existing routing warnings, anatomical compatibility problems and provisional
material parameters remain engineering work; module packaging is not a
biological validation or a collision-free guarantee.

Historical V50 distribution SHA-256 recorded by the initial repository:
`6fb7a6306a2e051233c3bc97a9f8ae6371dc4fe92e5afb21d8252ae375780f0a`.
This refactor does not reverify that archive checksum.
