"""Card texts, colours and matching sounds of the voice parts that V59 puts into the body."""
INFO = {
"hammer_head": ("Hammer of the drum organ.", "It shoots from side to side and hits a plate on each side. One slow hit makes a single tone, fast hits make a rattle."),
"hammer_stem": ("Springy stem of a hammer.", "It bends like a ruler and stores the pull of the muscle until the hook lets go."),
"hammer_plate": ("Flat, tight skin that the hammer hits.", "It rings like a drum skin. The three pairs have different sizes, so they give deep, middle and high tones."),
"plate_rim": ("Stiff ring around a drum plate.", "Holds the plate tight. Without it the plate would sound dull."),
"hammer_frame": ("Cartilage post behind the hammers.", "All three stems and all six rims stand on it, so a hit does not push the plates away."),
"hammer_muscle": ("Pair of muscles for one hammer.", "Pulls the hammer sideways into its hook, or keeps it swinging for a rattle."),
"drum_funnel": ("Funnel from a plate to an echo sac.", "Leads the beat into the sac, which works as the body of the drum."),
"bubble_pipe": ("Thin air pipe from the voice chest.", "Feeds the bubble openings under the left echo sac."),
"bubble_nozzle": ("Small opening under the slime pool.", "Six sizes from {n0} to {n1} mm. A wide opening makes big bubbles, and big bubbles sound deeper."),
"bubble_pool": ("Slimy pool at the bottom of the left echo sac.", "Air breaks into bubbles here. This makes the gurgle. It is drawn cut open, so you can see the bubbles."),
"bubble": ("Air bubble in the slime.", "It rings for a moment like a tiny bell when it breaks free."),
"flute_pipe": ("Thin air pipe from the voice chest.", "Brings air to the flute slit of the right echo sac."),
"flute_slit": ("Narrow slit at the mouth of the right echo sac.", "Blows a flat air jet over the opening, like lips on a bottle."),
"flute_edge": ("Sharp edge opposite the slit.", "The jet flips in and out here. That makes the whale-like hoot."),
"wet_lip": ("Wet, puckered ring at the voice opening.", "Sticks, pops open and flutters. This makes the clicks and the wet rattle."),
"throat_ring": ("Ring muscle around the voice outlet.", "Narrows the tube and changes the tone, like a tongue changes a vowel."),
"folds": ("Vocal fold: a soft lip in the windpipe.", "Breath makes it beat {lo} to {hi} times per second. The deep pair makes the rumble, the upper pair the reed tone."),
"resonator": ("Echo sac beside the windpipe.", "The two sacs have different sizes, {vl} and {vr} litres of air. They are also the drum bodies of the hammers."),
}
COLORS = {"plate": "f3e2b8", "slime": "3fb8a8", "bubble": "e9fbf8", "wet lip": "c65a5c", "fold": "e08f8a"}
# part info -> one of the clips that the viewer carries
SOUND = {"hammer_head": "strike", "hammer_stem": "strike", "hammer_plate": "strike", "plate_rim": "strike", "hammer_frame": "rattle", "hammer_muscle": "rattle", "drum_funnel": "strike", "bubble_pipe": "gurgle", "bubble_nozzle": "gurgle", "bubble_pool": "gurgle", "bubble": "gurgle", "flute_pipe": "hoot", "flute_slit": "hoot", "flute_edge": "hoot", "wet_lip": "flutter", "throat_ring": "flutter", "folds": "rumble", "fold_muscle": "reed", "resonator": "call", "voice_chest": "call"}
