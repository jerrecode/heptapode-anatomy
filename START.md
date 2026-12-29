# Heptapod V60 • sequential physiology
Open Heptapod-V60.html offline and expand Physiology replay. The GLB and 3D surfaces are the supplied static V59. Sound clips and hammer movement retain their original controls. No geometry has been regenerated.

Run from this directory with Python 3.10+ and NumPy. No pip project install required.
```sh
export OPENBLAS_NUM_THREADS=1
python verify60.py
python viewer60.py
python cycle60.py init --case depleted
python cycle60.py breathe
python cycle60.py digest
python cycle60.py circulate
python cycle60.py actuate
python cycle60.py cycle
```
Each command updates state60.json atomically. Use --file for separate trials. Init resets this file. Use one writer. next executes the expected stage. cycle advances four stages. The verifier runs in memory and checks JSON restart equivalence. This update uses the anatomy and physiology packages of the full checkout. V55–57 include test fixtures only.

## Scope of the experiment
V59 report data provide sac volumes, lung sizes, gut time scale, basal demand, blood volume, cardiac output and neural delay. New coefficients are hypotheses. Time step 20 ms with five gas substeps. Refined case halves both. Gas is isothermal. All chambers have one-way flows. A common voice chest drains through parallel voice and relief resistances. Prescribed bellows run even in anoxia. No new acoustic synthesis.

The circulation has a venous pool, lung pool, arterial pool and seven regional beds. Flow is pulsatile and divided using relative area squared. Equal incoming and outgoing volumes maintain each compartment. Finite stocks track three gas species and glucose equivalents, accounting for external flow, oxidation and gut waste. The fed trial begins with material already in the intestine. Oxygen depletion starts at 0.4 mmol/L with exchange off. Anoxia starts with zero blood oxygen and exchange off.
The energy check covers oxidation at 2700 J/mmol, basal costs, positive shortening at 23% efficiency and heat. It excludes respiratory pump and gut power, water balance, elastic storage and detailed organ metabolism. The simplified 49 digit controller uses three antagonistic pairs each, 8 cm travel, delayed local feedback, viscoelastic pad lag and fatigue. It is independent of the V46 tendon solver. Pressure reaching each ink sac uses assumed 5.5% transmission. No actual leakage test.

## Remaining work in priority order
1. Inspect the 24.4 mm gonad R vein and radial root 3 contact. V56 checks.merging exempts contacts by type. The strict check in results60.json retains this pair until the lumen union and wall boundary are verified. No transfer of older route clearances. Rebuild with full base, audit all branch walls and attachments, then jointly fit adjacent structures.
2. Replace normalized digit coordinates with mesh attachments, pulley contacts and cartilage limits. Measure contact loads, tendon slip and hydraulic volume. Couple leg dynamics and plantar isolation under stance.
3. Charge pump work, route absorption through liver, model kidney and water transport, individual compliant capillaries and venous valves. Drive acoustic membranes from chest pressure. Extend sensing, immune, reproductive and endocrine feedback.
4. Bind motion to mesh deformation, test inverted regions and skin coverage, benchmark adaptive detail and browser memory on Android. No full inherited regression or physical validation claimed.
