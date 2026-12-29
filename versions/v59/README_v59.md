# V59 one body

V58 had the voice organ as a separate model. V59 puts it inside the V56 body and corrects organ sizes on the way.

| File | What it is |
|---|---|
| `viewer59.html` | 3D atlas, one file, works offline. Now with sound |
| `heptapod59.glb` | 3D model for Blender: all parts, plus branches wider than 10 mm |
| `sections59.png` | Cross-sections |
| `report59.json` | All numbers, valves, checks and collisions |

Rebuild: `python -m heptapod v59 --output-dir versions/v59` (about 7 minutes, NumPy and Pillow).
With a C compiler and ffmpeg the sound clips are rendered new. Without them the stored clips are used.

## What is new

| Part | V56 | V59 |
|---|---|---|
| Drum hammers in the body | none | 3 hammers between 6 plates, with stems, muscles, a cartilage post, funnels, blood vessels and nerves |
| Echo sacs | empty bags | also the drum bodies; the left one holds a slime pool with 6 bubble openings, the right one a flute |
| Vocal folds | simple wedges | the shape that the sound model uses |
| Voice openings | muscle ring | plus wet lips and throat rings |
| Voice tubes | cut through two air sacs | have their own room |
| Largest organ size error | 49 % (an adrenal gland) | 6 % (the brain) |
| Middle organ size error | 3.7 % | 0.9 % |
| Gut length | 43 m | 50 m, which is what the food needs |

In the viewer, "Look closer" starts with the voice organ, the hammers, the slime pool and the flute.
Voice parts have a "Hear" button. The hammers swing while their sound plays, and also with "Breathe".

## Same organ in body and sound

The sound model of V58 was run again with the gas volumes measured in this body.

| Space | Body | V58 sound model |
|---|---|---|
| Voice chest | 18.7 L | 18.8 L |
| Left echo sac | 17.2 L | 17.1 L |
| Right echo sac | 10.5 L | 10.3 L |

The slime pool (1.3 L) lies inside the left sac, so it takes a small part of that volume.

## How the sizes were fixed

- Every organ gets a last correction on the same fine grid that its mesh is cut from. Big organs go first.
- Small glands hold together better between big neighbours, because their growth field is steeper.
- The gut tries several loop spacings and keeps the coil whose length fits best.

## Results

All 32 checks pass. Mass is 20.7 t for a 21.0 t design. 0 of 94,825 sample points lie in two organs.
No voice part lies more than 3 mm inside an organ or a big vessel where it does not belong.

## Limits, please read

- The organism and its voice organ are invented. The film sounds were made by sound designers.
- "Passes" means consistent with physics and animal scaling, not proven.
- The sound does not run in the viewer. It plays 8 recorded clips from the simulation.
- The hammers swing slower than in the simulation, so that the eye can follow. Their muscles do not move.
- The slime pool is drawn cut open. A real one would be closed.
- Funnels are part of the 3D model, but the sound model does not calculate them as tubes.
- Fine vessels can still pass through a neighbouring organ on their way. They are not in the collision check.
- All other limits of V56 still apply: see `versions/v56/README_v56.md`.
