# Heptapod Genesis V50 — integrated distribution

Complete V47 anatomy and historical assets plus V48 and V49 physiological solvers. V50 adds a unified runner and offline atlas with five systemic replay scenarios. No geometry changes or live muscle feedback. See README_v47.md, README_v48.md, README_v49.md and TODO47.md for original scope and open requirements.

Install: `python -m pip install -r requirements.txt`.
Open `viewer50.html` offline. Full static 3D model: `models47/whole_body.glb`. Original voice: `voice47.wav`.
Run `python run50.py physiology` to regenerate V48/V49 results, then `python viewer50.py` to refresh the atlas. `python run50.py all --node` runs the full staged pipeline (not rerun for this release). `python run50.py refresh --node` also regenerates the original atlas and GLB.

V50 verification: V48 and V49 scenario suites rerun; original viewer mock (20 cases) and new viewer mock (five scenarios, both endpoints) passed. Native Android rendering, full inherited regressions and physical coupling not verified. Geometry and audio remain unchanged. V49 gas/blood exchange is bidirectional; gut and mechanical inputs remain replayed. Timelines are independent, not synchronized to anatomical pose. All biological parameters speculative.
