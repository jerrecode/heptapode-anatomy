# Heptapod Genesis

Speculative anatomical and physiological simulation of a seven-limbed organism.
The physical and biological parameters are hypothetical, not measurements.

## Install on Termux or Linux

Python 3.10+ and NumPy 2.x are required. On Termux use the Python and NumPy
packages already available for your device; installing the project in editable
mode does not require building its own compiled extension.

```sh
python -m pip install -e .
export OPENBLAS_NUM_THREADS=1
python -m heptapod --version
python -m unittest discover -s tests -v
```

## V60 physiology

Run `python run60.py all` or `python -m heptapod v60 all` from an editable checkout.
Open Heptapod-V60.html offline. Use `python run60.py init` once, then
`python run60.py cycle` to advance outputs/v60/state60.json. Use --file to select an existing checkpoint.
The older cycle60.py standalone command still defaults to the current directory.
See START.md for model limitations. The V59 hammer compatibility values use the saved drum report and GLB plate thickness. The smallest plate density assumes the minimum allowed thickness.

## V59 one body

Open `versions/v59/viewer59.html` in a browser. It works offline and on a phone.
The voice organ with its hammers now sits inside the body. Tap "Drum hammers", press "Hear", and they swing.

```sh
python -m heptapod v59                 # or: python run59.py   (about 7 minutes, NumPy + Pillow)
HEPTAPOD_FULL=1 python -m unittest tests.test_v59 -v
```

Details, results and limits: [versions/v59/README_v59.md](versions/v59/README_v59.md).

## V57 voice

Run `python run57.py` for the V57 model. The V59 viewer uses its stored clips for hammer sounds unavailable in the V57 catalogue.

## V56 fine anatomy

Open `versions/v56/viewer56.html` in a browser. It works offline and on a phone.
Zoom in and finer branches appear. "Look closer" jumps into a lung, a valve, the ink works and more.

```sh
python -m heptapod v56                 # or: python run56.py   (about 5 minutes, NumPy + Pillow)
HEPTAPOD_FULL=1 python -m unittest tests.test_v56 -v
```

Details, results and limits: [versions/v56/README_v56.md](versions/v56/README_v56.md).

## V55 whole-body anatomy

Open `versions/v55/viewer55.html` in a browser. It works offline and on a phone.
Peel layers, slice the body, tap a part to read what it does and why it has that size.

```sh
python -m heptapod v55                 # or: python run55.py   (about 2 minutes, NumPy + Pillow)
HEPTAPOD_FULL=1 python -m unittest tests.test_v55 -v
```

Details, results and limits: [versions/v55/README_v55.md](versions/v55/README_v55.md).

## Run the simulations

```sh
# V54 packaged reconstruction (same physical model, new package architecture)
python -m heptapod v54
# Equivalent legacy entry points
python run54.py
python versions/v54/reintegrate54.py
# Choose a different output location
python -m heptapod v54 --output-dir ./outputs/experiment

# Historical V50 integration pipeline; installs/runs nothing at import time
python run50.py all
python run50.py prior
python -m heptapod legacy physiology
```

The V54 runner now writes `outputs/v54/report54.json` and
`outputs/v54/state54.npz` by default, rather than overwriting the checked-in
V54 reference artifacts. Both artifacts retain the historical schemas. The
V50 runner remains a legacy pipeline whose scripts regenerate files *inside*
`versions/v50`; review `git status` after running it. For isolated historical
runs, copy that directory elsewhere and pass `--baseline-dir /path/to/copy`.

The same commands are available through the installed `heptapod` console script.

## Use the package from Python

```python
from heptapod.anatomy import joints, foot43
from heptapod.mechanics import coupled
from heptapod.physiology import physiology47, physiology51

q, trace = coupled.run(duration=0.1)
p = joints.sweep(0.5, 0.075, 0.29)
gut = physiology47.gut_run(duration=10)
gas_motor = physiology51.run(duration=1)
```

Package functions do not need to be invoked from the checkout directory.
Data-dependent functions accept a keyword `baseline_dir`; alternatively set
`HEPTAPOD_BASELINE_DIR`. Editable installations locate the checkout
automatically. A normal wheel installation includes the reusable Python code,
not the historical atlases, GLBs, traces or viewer assets; supply a valid
resource directory explicitly when using those functions.

## Status

Version 0.59.0 puts the voice organ into the body and corrects organ sizes in `heptapod.genesis59`. Version 0.58.0 added hammers and drums to the simulated voice organ in `heptapod.voice57`. Version 0.56.0 added the V56 fine anatomy in `heptapod.genesis56`. It builds on the V55 body in
`heptapod.genesis55`, which still builds and passes its own checks. The text below describes
the retained V54.1 package, which V55 and V56 leave unchanged.

The V50 baseline and original V54 exports remain available under `versions/`.
The new package contains 30 migrated reusable model modules as well as a shared
V54 integration API. Legacy whole-body geometry, exports and atlas generation
remain on the historical runner pending safe migration of their mutable global
state. V53 is not asserted to be imported by this change.

V54 (not V55) still has overlapping proximal limb roots, fixed roots, unverified
deformed volume preservation and no whole-body physiology coupling.
See [ARCHITECTURE.md](docs/ARCHITECTURE.md) and [tests](tests/README.md).
