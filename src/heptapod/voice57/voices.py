"""Scores for the voice organ: only muscle and breath commands, never a waveform.

Each entry says what the muscles do. `basis` states where the idea for the sound comes from:
film    = a source recording or description that the makers of the film confirmed (or a paper citing their featurette)
claim   = named by one second-hand source, not confirmed
novella = described in Ted Chiang's text        script = only in a copy of the screenplay
extra   = not documented for heptapods, but this organ can do it
"""
import numpy as np
from heptapod.voice57 import organ as V

SHUT1, SHUT2 = dict(gap1=-.003, f1=60.), dict(gap2=-.0015, f2=200.)
OPEN1, OPEN2 = dict(gap1=.009, f1=26.), dict(gap2=.008, f2=130.)
NECK, WIDE = 1.25e-3, .010


def env(sec, top, on=.12, off=.20, start=.05):
    return [(0, 0), (start, 0), (start+on, top), (sec-off-.10, top), (sec-.10, 0), (sec, 0)]


def curve(sec, *pts):
    """Smooth muscle movement through (share of time, value) points."""
    x = np.array(pts, float); t = np.linspace(0, 1, 160); y = np.interp(t, x[:, 0], x[:, 1]); k = np.hanning(17); k /= k.sum(); y = np.convolve(np.pad(y, 8, mode="edge"), k, "valid"); return list(zip(t*sec, y))


def gate(sec, rate, lo, hi, duty=.5, t0=.1, t1=None, sharp=.25):
    """Muscle twitches: a value that switches between lo and hi `rate` times a second."""
    out = [(0, lo)]; t1 = sec - .15 if t1 is None else t1; t = t0; T = 1/rate; i = 0
    while t + T < t1: out += [(t, lo), (t + sharp*T*duty, hi), (t + T*duty*(1-sharp*.2), hi), (t + T*duty*(1+sharp), lo)]; t += T*(1 + .04*np.sin(7.1*i)); i += 1
    return out + [(sec, lo)]


def live(tr, sec, seed=1, amount=1.):
    """Living muscle is never still: slow tremor on tension, closure and pressure."""
    rng = np.random.default_rng(seed); t = np.arange(int(sec*1000)+1)/1000.; S = V.score(sec, **tr); ix = {k: i for i, k in enumerate(V.CONTROLS)}
    for k, s in (("p_res", .035), ("f1", .018), ("f2", .012), ("f_lip", .025), ("a_jet", .02), ("vol_r", .01)):
        w = np.interp(t, np.arange(0, sec+.3, .11), rng.normal(size=len(np.arange(0, sec+.3, .11)))); w = np.convolve(np.pad(w, 60, mode="edge"), np.hanning(121)/60., "valid"); S[:, ix[k]] *= 1 + amount*s*w
    return S


def catalogue():
    c = []
    def add(key, title, basis, why, mech, sec, tr, medium="air", change=None, seed=1, amount=1.): c.append(dict(key=key, title=title, basis=basis, why=why, mech=mech, seconds=sec, score=live(tr, sec, seed, amount), medium=medium, change=change or {}))
    add("rumble", "Deep rumble", "film", "Low, alive body sound. The makers wanted a very low, frightening but smooth voice.", "Breath pushes the heavy lower folds apart, tissue tension pulls them shut.", 5.,
        dict(p_res=env(5, 4200, .5, .9), a_feed=4e-4, gap1=.0003, f1=curve(5, (0, 17), (.3, 23), (.7, 20), (1, 14)), **OPEN2, neck_l=NECK, neck_r=NECK, squeeze=curve(5, (0, .2), (.5, .6), (1, .1))))
    add("lament", "Resonant lament", "film", "The editor describes one deep, resonant call when Louise touches the glass.", "Both fold pairs speak together while the throat ring slowly opens.", 8.,
        dict(p_res=env(8, 5200, 1.2, 1.8), a_feed=4e-4, gap1=.0002, f1=curve(8, (0, 22), (.35, 34), (.6, 31), (1, 16)), gap2=curve(8, (0, .004), (.25, .0005), (.75, .0005), (1, .004)), f2=curve(8, (0, 70), (.35, 118), (.55, 104), (1, 58)), neck_l=curve(8, (0, 0), (.4, NECK), (1, NECK)), squeeze=curve(8, (0, .8), (.4, .1), (.7, .5), (1, .8))))
    add("reed", "Bagpipe call", "film", "Breath through bagpipes was one of the source sounds.", "The air sacs act as the bag, the tight upper folds as the reed.", 4.5,
        dict(p_res=env(4.5, 4600, .25, .3), a_feed=5e-4, **OPEN1, gap2=.00045, f2=curve(4.5, (0, 104), (.18, 140), (.42, 138), (.47, 112), (.70, 110), (.76, 158), (1, 154)), squeeze=.15))
    add("hoot", "Flute call", "film", "A Maori flute and the organ-like kokako bird were source sounds.", "Both fold pairs stay shut. A thin air jet blows across the mouth of the right resonator, like a bottle.", 5.,
        dict(p_res=[(0, 0), (.1, 500), (.9, 560), (1.0, 1900), (1.9, 2100), (2.0, 1150), (2.9, 1050), (3.0, 330), (4.2, 300), (4.6, 0), (5, 0)], a_feed=5e-4, **SHUT1, **SHUT2, a_jet=8e-5, neck_r=NECK, vol_r=curve(5, (0, 1), (.5, .4), (1, .8)), squeeze=curve(5, (0, 0), (.5, .3), (1, 0))))
    add("two", "Two voices at once", "film", "Kokako and tui birds sing with two sources. The film used both.", "The upper folds sing through the right opening while the left lips beat slowly.", 5.,
        dict(p_res=env(5, 4300, .4, .6), a_feed=8e-4, **OPEN1, gap2=.0005, f2=curve(5, (0, 120), (.35, 170), (.65, 128), (1, 160)), lip_l=.0012, lip_r=.010, f_lip=curve(5, (0, 9), (.5, 15), (1, 8)), squeeze=.1), change=dict(lip_adh=600.))
    add("gurgle", "Wet gurgle", "film", "Camel gurgling and a water-filled paper lung were source sounds.", "Gas bubbles through the liquid pool of the left resonator. Each bubble rings by itself.", 4.5,
        dict(p_res=[(0, 0), (.2, 2200), (.8, 4200), (1.3, 2000), (1.9, 4800), (2.6, 2600), (3.2, 5200), (3.9, 2200), (4.3, 0), (4.5, 0)], a_feed=5e-4, gap1=.009, f1=30., gap2=gate(4.5, 1.3, -.004, .0004, .22, t0=.7), f2=150., a_bub=curve(4.5, (0, 1e-5), (.3, 6e-5), (.6, 2e-5), (.8, 7e-5), (1, 1e-5)), neck_l=NECK))
    add("grunt", "Grunt and snort", "film", "Pigs were a source sound.", "Pressed, lopsided folds and high pressure drive the tissue into rough, irregular beating.", 3.2,
        dict(p_res=[(0, 0), (.1, 0), (.16, 9000), (.42, 6500), (.55, 0), (1.0, 0), (1.06, 11000), (1.5, 7000), (1.65, 0), (2.0, 0), (2.05, 9500), (2.75, 5200), (2.95, 0), (3.2, 0)], a_feed=8e-4, gap1=-.0004, f1=34., asym1=.62, gap2=.0006, f2=95., asym2=.71, squeeze=.55, neck_l=NECK))
    add("breath", "Breath in, breath out", "film", "The water-filled paper lung was built to simulate breathing.", "No fold touches. Fast air tears into turbulence at the narrow places.", 5.5,
        dict(p_res=[(0, 0), (.3, 500), (1.2, 3000), (2.0, 700), (2.5, 0), (3.0, 300), (3.8, 4200), (4.7, 900), (5.2, 0), (5.5, 0)], a_feed=9e-4, gap1=.007, f1=60., gap2=curve(5.5, (0, .0016), (.35, .0010), (.6, .0020), (1, .0012)), f2=600., squeeze=curve(5.5, (0, .7), (.5, .2), (1, .75))))
    add("moan", "Whale-like moan", "film", "The sound editor calls the voices whale-like. Real whale recordings are not confirmed.", "The lips almost close, so most of the sound leaves through the skin over the sacs.", 6.,
        dict(p_res=env(6, 5200, .8, 1.), a_feed=4e-4, **OPEN1, gap2=.0006, f2=curve(6, (0, 48), (.12, 52), (.33, 96), (.5, 62), (.72, 122), (1, 44)), neck_l=NECK, neck_r=NECK, lip_l=.0034, lip_r=.0034, f_lip=220., squeeze=.3))
    add("flutter", "Flutter of the novella", "novella", "The book has no larynx sound at all. A puckered opening flutters, like a wet dog shaking itself.", "Both fold pairs stay wide open. Breath makes the wet lips beat, as in a horse snort.", 4.,
        dict(p_res=[(0, 0), (.1, 1700), (1.1, 1300), (1.25, 300), (1.5, 2300), (2.5, 1700), (2.7, 300), (2.95, 2900), (3.7, 1400), (3.9, 0), (4, 0)], a_feed=9e-4, **OPEN1, **OPEN2, lip_l=.0010, lip_r=.0014, f_lip=curve(4, (0, 10), (.27, 15), (.35, 9), (.65, 20), (.75, 14), (1, 8)), squeeze=curve(4, (0, .1), (.3, .7), (.5, .2), (.7, .8), (1, .3))), change=dict(lip_adh=600.))
    # a "sentence": the same flutter organ with fast changes of tension, squeeze and breath
    rng = np.random.default_rng(16); T, x = 6.5, .15; p, f, q, lip = [(0, 0), (.1, 0)], [(0, 20)], [(0, .2)], [(0, .0005)]
    while x < T - .9:
        d = rng.uniform(.13, .42); a, b = rng.uniform(1300, 4200), rng.uniform(9, 40); p += [(x+.02, a), (x+d*.75, a*rng.uniform(.6, 1.1)), (x+d, rng.choice([0, 300, 1100]))]; f += [(x, b), (x+d, b*rng.uniform(.65, 1.5))]; q += [(x, rng.uniform(0, .85)), (x+d, rng.uniform(0, .85))]; lip += [(x, rng.uniform(.0004, .0022))]; x += d + (rng.uniform(.10, .30) if rng.random() < .28 else .02)
    p += [(x+.02, 0), (T, 0)]; add("speech", "Heptapod A, a made-up sentence", "novella", "Shows how one opening could carry speech: rate, tightness, throat shape and breath all change. The words mean nothing.", "Wet lips only, with fast muscle changes.", T, dict(p_res=p, a_feed=9e-4, **OPEN1, **OPEN2, lip_l=lip, lip_r=[(a, b*.8) for a, b in lip], f_lip=f, squeeze=q), change=dict(lip_adh=600.))
    add("click", "Double click", "script", "A copy of the script gives 'time' as a double click.", "The wet lips are pressed shut. Pressure builds up until the film tears, then muscle shuts them again.", 2.2,
        dict(p_res=[(0, 0), (.1, 7000), (2.0, 7000), (2.1, 0), (2.2, 0)], a_feed=3e-4, **OPEN1, **OPEN2, lip_l=[(0, -.004), (.50, -.004), (.505, .002), (.515, -.004), (.70, -.004), (.705, .002), (.715, -.004), (1.45, -.004), (1.455, .002), (1.465, -.004), (1.62, -.004), (1.625, .002), (1.635, -.004), (2.2, -.004)], lip_r=-.004, f_lip=95.), amount=.2)
    add("ratchet", "Ratchet", "extra", "Not documented for heptapods. Sperm whales make click trains with lips like these.", "Slack, sticky lips: they tear open, leak, and stick again. The leak through the folds sets how fast the pressure returns.", 4.,
        dict(p_res=[(0, 0), (.15, 2500), (3.7, 5200), (3.85, 0), (4, 0)], a_feed=3e-4, **OPEN1, f2=400., gap2=curve(4, (0, .00006), (.4, .0001), (1, .0005)), lip_l=-.0005, lip_r=-.004, f_lip=curve(4, (0, 9), (.5, 14), (1, 34))))
    add("purr", "Purr", "claim", "Cat purrs are named by one second-hand source only.", "A muscle opens and closes the deep folds about 23 times a second.", 4.5,
        dict(p_res=env(4.5, 1500, .5, .6), a_feed=5e-4, gap1=gate(4.5, 23., -.0010, .0016, .5), f1=38., gap2=.0045, f2=130., neck_l=NECK, squeeze=.4))
    add("throat", "Throat drone", "extra", "Human throat singers use a second fold pair at half speed. The film score has this, the alien voices do not.", "Every second beat of the upper folds comes out different, so the tone drops to half the pitch. The model does this by itself.", 6.,
        dict(p_res=env(6, 4000, .3, .6), a_feed=5e-4, gap1=.0015, f1=34., gap2=.0004, f2=curve(6, (0, 82), (.06, 84), (.16, 130), (1, 130)), squeeze=curve(6, (0, .1), (.2, .35), (.4, .05), (.6, .4), (.8, .1), (1, .3)), neck_r=NECK))
    add("scream", "Rising scream", "extra", "The upper limit of this organ.", "The upper folds are stretched to about 2 MPa, near the limit of living tissue.", 3.5,
        dict(p_res=[(0, 0), (.1, 2500), (1.6, 9000), (2.7, 9500), (3.2, 2000), (3.4, 0), (3.5, 0)], a_feed=5e-4, **OPEN1, gap2=.0004, f2=curve(3.5, (0, 90), (.5, 290), (.75, 300), (1, 110)), asym2=curve(3.5, (0, 1), (.55, 1), (.7, .93), (1, 1)), squeeze=.2))
    return c


def render(item, fs=48000, seed=None, medium=None):
    """Run the physics and return (audio in Pa at 5 m, diagnostics, parameters)."""
    p = V.params(medium or item["medium"], **item["change"]); out, d = V.simulate(item["score"], p); x = out[:, 3]
    n = 63; h = np.sinc((np.arange(n)-n//2)/2.1)*np.hamming(n); h /= h.sum(); y = np.convolve(x, h, "same")[::int(p["fs"]//fs)]; return y, d, p
