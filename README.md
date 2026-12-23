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

Version 0.54.1 is an architecture and regression checkpoint, **not V55**.
The V50 baseline and original V54 exports remain available under `versions/`.
The new package contains 30 migrated reusable model modules as well as a shared
V54 integration API. Legacy whole-body geometry, exports and atlas generation
remain on the historical runner pending safe migration of their mutable global
state. V53 is not asserted to be imported by this change.

V54 still has overlapping proximal limb roots, fixed roots, unverified
deformed volume preservation and no whole-body physiology coupling.
See [ARCHITECTURE.md](docs/ARCHITECTURE.md) and [tests](tests/README.md).
