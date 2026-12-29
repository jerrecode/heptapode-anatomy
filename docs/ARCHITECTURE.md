# Architecture — 0.60.0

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
  genesis55/       V55 whole-body anatomy (see below)
  genesis56/       V56 fine anatomy on top of V55 (see below)
  genesis59/       V59: V56 body with the voice organ inside, corrected organ sizes (see below)
  voice57/         voice organ (V57) with hammers and drums (V58): physics, sounds, page (see below)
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

## V55 anatomy package (`heptapod.genesis55`)

```text
plan.py     body plan, body-wall layers, limb axis, demand-driven sizes (`sizes(M)`)
organs.py   fixed structures, organ seeds, `Packing` (exclusive space, volume targets)
route.py    A* vessel routing, Murray trees, overlap relaxation, trees inside organs
trunk.py    trunk, skeleton, senses, gut, heart and voice meshes
limb.py     limb and foot (foot, digits, fibre tracks and plantar vessels reuse V43-V46)
checks.py   statics, circulation, airway, nerve, heat and vision checks on built geometry
build.py    assembly, collision audit, mass budget
export.py   report, GLB, viewer, section plates      info.py  text shown for each part
core.py     NumPy-only geometry kernel (sweeps, surface nets, distance maps)
```

Milestones of the list above: 3 is done in V55. 4 and 6 are done for static geometry only.
1, 2 and 5 are still open, and V45-V51 physiology still runs on its own geometry.

## V56 anatomy package (`heptapod.genesis56`)

V56 reuses the V55 packing and routing through a `variant` hook in `genesis55.build.assemble`.
With `variant=None` the V55 build is unchanged.

```text
variant.py   changes to the body plan before packing: bigger lungs, slime gland, ink stores, new lines
trees.py     `Forest`: every fine branch as nodes (position, radius, parent); growth, Murray radii
bones.py     vertebrae, ribs, hip bones, thigh bone, leg bones, crown struts; mesh decimation
tubes.py     layered tube walls, muscle spirals, wall vessels, gut lining and nerve net
valves.py    passive leaflet valves and active ring valves, each with a pressure check
lungs.py     two air trees per lung, exchange tubes, air pockets, blood vessels
detail.py    organs, hearts, body wall, muscles, gut      nerves.py  brain and senses
legs.py      one leg and foot                             plumbing.py  trunk tubes and their valves
checks.py    rooted trees, containment, bones, valves, air trees
build56.py   assembly      export.py  report, viewer, GLB      info.py  text for each part
```

Branches are not triangle meshes. The viewer stores them as nodes in two textures and draws each
piece as one camera-facing strip shaded like a round tube. Pieces too small to see are skipped,
so a phone can show the whole body and still zoom into the finest branch.

## V57 voice package (`heptapod.voice57`)

```text
solver.c             all physics: gas tubes, sacs, folds, wet lips, bubbles, flute jet, hammers and plates, turbulence, radiation
voice.wasm           the same file compiled for the browser
organ.py             sizes, tissue, gases, muscle commands, bridge to the C code
voices.py            22 scores: muscle and breath commands only, no waveforms
verify.py            checks against theory and animal data
geometry.py          3D parts with the same sizes, in V56 body coordinates
export.py            WAV files, spectrograms, report, GLB, page      page.template.html  the page
```

Rebuild `voice.wasm` after changing `solver.c`:
`pip install ziglang` and then `python -m ziglang cc -target wasm32-wasi -mexec-model=reactor -O3 -ffast-math
-fno-finite-math-only -Wl,--export=run,--export=malloc,--export=free,--strip-all,--initial-memory=67108864,--max-memory=1073741824 -o voice.wasm solver.c -lm`


## V59 one body (`heptapod.genesis59`)

```text
variant.py           plan changes: room for hammers, post and voice tubes; size correction; choice of the gut coil
voice.py             folds, drums, slime pool, flute and lips, fitted to the real shape of the packed sacs
build.py             assembly: V55 packing, V56 details, voice organ
checks.py            fit and collision checks of the voice organ
sound.py             renders the viewer clips with voice57 and the measured sac volumes    clips59.json  stored clips
info.py              card texts, colours, which part plays which clip
export.py            settings for the V56 exporter      viewer59.template.html  the viewer
```

`genesis55.build.assemble` got four optional hooks for a variant: `after_relax`, `TUNES`, `polish` and `coil`.
Without them V55 and V56 build as before. `genesis56.export.write` takes a `kit` with names, texts and extra checks.

## V60

heptapod.genesis60 dispatches the checkout scripts as child processes. Simulation stages share a JSON checkpoint. The V59 report and viewer remain read-only inputs. An installed wheel can locate them via --project.
