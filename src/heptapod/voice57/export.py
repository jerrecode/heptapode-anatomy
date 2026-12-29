"""Render all sounds, measure them, check the physics and write the release files."""
import base64
import json
import subprocess
import tempfile
import shutil
import wave
from pathlib import Path
import numpy as np
from heptapod.voice57 import organ as V, voices as W, verify as K

FS = 48000


def trace(item, d, rate=40):
    """Slow envelopes for the moving picture: chest kPa, opening and beat size of folds and lips, bubbles, slit, throat ring."""
    s = 2000//rate; n = len(d["chest_Pa"])//s; q = lambda x, f: [float(f"{v:.3g}") for v in f(x[:n*s].reshape(n, s), axis=1)]; c = item["score"]; ix = V.CONTROLS.index; pick = lambda k: [float(f"{v:.3g}") for v in c[np.minimum(np.arange(n)*1000//rate, len(c)-1), ix(k)]]
    return dict(p=q(d["chest_Pa"]/1e3, np.mean), a1=q(d["fold1_m2"]*1e4, np.mean), b1=q(d["fold1_m2"]*1e4, np.ptp), a2=q(d["fold2_m2"]*1e4, np.mean), b2=q(d["fold2_m2"]*1e4, np.ptp), l=q(np.minimum(d["lipL_m2"], 2.9e-3)*1e4, np.mean), m=q(np.minimum(d["lipL_m2"], 2.9e-3)*1e4, np.ptp), r=q(np.minimum(d["lipR_m2"], 2.9e-3)*1e4, np.mean), o=q(np.minimum(d["lipR_m2"], 2.9e-3)*1e4, np.ptp), u=q(d["bubble_gas"]*1e3, np.mean), j=[float(x > 1e-6) for x in pick("a_jet")], s=pick("squeeze"))


def measure(y, d):
    """What a listener would note: loudness, dominant pitch, spread of the spectrum, beat rate of each source."""
    f, s = K.spectrum(y, FS, 8, 12000, 1); e = s**2; cum = np.cumsum(e)/e.sum(); m = len(d["flow1"]); mid = slice(int(.35*m), int(.75*m)); out = dict(level_dB_at_5m=round(K.level(y), 1), loudest_Hz=round(float(f[e.argmax()]), 1), half_energy_below_Hz=round(float(f[np.searchsorted(cum, .5)]), 1), ninety_percent_below_Hz=round(float(f[np.searchsorted(cum, .9)]), 1))
    for k, nm, lim in (("fold1_m2", "deep_folds_Hz", 6e-5), ("fold2_m2", "upper_folds_Hz", 6e-5), ("lipL_m2", "lips_Hz", 6e-5)):
        x = np.minimum(d[k][mid], 2.9e-3); r, h = K.pitch(x, 2000., 4, 500) if np.ptp(x) > lim and x.std() > .12*x.mean() else (0, 0); out[nm] = round(r, 1) if h > .3 else None
    return out


def write_wav(path, y, gain):
    with wave.open(str(path), "wb") as w: w.setnchannels(1); w.setsampwidth(2); w.setframerate(FS); w.writeframes(np.clip(np.rint(y*gain*32767), -32767, 32767).astype("<i2").tobytes())


def mp3(path):
    if not shutil.which("ffmpeg"): return None
    with tempfile.TemporaryDirectory() as t: q = Path(t)/"a.mp3"; subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", str(path), "-ac", "1", "-b:a", "96k", str(q)], check=True); return base64.b64encode(q.read_bytes()).decode()


def picture(rows, path):
    """Spectrogram sheet with a logarithmic pitch axis."""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(4, 4, figsize=(17, 13), facecolor="#1a141f"); 
    for a, (c, y) in zip(ax.ravel(), rows):
        n = 4096; h = 480; w = np.hanning(n); z = np.pad(y, n//2); S = np.array([np.abs(np.fft.rfft(z[i:i+n]*w)) for i in range(0, len(y), h)]).T; f = np.fft.rfftfreq(n, 1/FS); L = 20*np.log10(S/S.max() + 1e-6); a.pcolormesh(np.arange(L.shape[1])*h/FS, f[1:], L[1:], vmin=-62, vmax=-4, cmap="magma", shading="auto", rasterized=True); a.set_yscale("log"); a.set_ylim(15, 6000); a.set_yticks([20, 50, 100, 200, 500, 1000, 2000, 5000], ["20", "50", "100", "200", "500", "1k", "2k", "5k"]); a.minorticks_off(); a.set_title(c["title"], color="#f4ede4", fontsize=13); a.tick_params(colors="#cbbfcc")
    for a in ax[:, 0]: a.set_ylabel("Hz", color="#cbbfcc")
    for a in ax[-1]: a.set_xlabel("seconds", color="#cbbfcc")
    fig.tight_layout(); fig.savefig(path, dpi=75, facecolor=fig.get_facecolor()); plt.close(fig)


def glb(path):
    from heptapod.genesis55 import export as E55
    from heptapod.voice57 import geometry as G
    keep = dict(E55.COLORS); E55.COLORS.update(G.COLORS)
    try: parts = [dict(p, system="voice", group="body", info="", nested=False) for p in G.build()]; E55.glb(dict(parts=parts), path)
    finally: E55.COLORS.clear(); E55.COLORS.update(keep)
    return len(parts)


def run(output_dir, log=print):
    out = Path(output_dir); (out/"sounds").mkdir(parents=True, exist_ok=True); rows, table, web = [], [], []
    for c in W.catalogue():
        y, d, p = W.render(c); y = y - np.mean(y); g = .89/np.abs(y).max(); f = out/"sounds"/f"{len(rows)+1:02d}_{c['key']}.wav"; write_wav(f, y, g); m = measure(y, d); rows.append((c, y)); table.append(dict(key=c["key"], title=c["title"], basis=c["basis"], idea=c["why"], mechanism=c["mech"], seconds=c["seconds"], peak_Pa_at_5m=float(np.abs(y).max()), wav_gain=float(g), **m)); web.append(dict(key=c["key"], title=c["title"], basis=c["basis"], why=c["why"], mech=c["mech"], dB=round(m["level_dB_at_5m"]), sec=c["seconds"], mp3=mp3(f), t=trace(c, d))); log(f"{c['title']:32s} {m}")
    chk, ok = K.run(); n = glb(out/"voice57.glb"); picture(rows, out/"spectrograms57.png")
    rep = dict(version="0.57.0", checks=ok, all_passed=all(ok.values()), measurements=chk, sounds=table, organ=V.BASE, nozzles_m=V.NOZZLES, media=V.MEDIA, parts=n, limits=["no measured data of heptapod voices exist, so likeness to the film is a design aim and not a test result", "one-dimensional air flow with two-mass folds; no 3D flow and no 3D tissue waves", "bubbles do not touch, merge or deform", "muscle commands are written by hand; no brain or language is modelled", "the flute jet, noise strength and wall data are textbook-style estimates", "the new parts have the body coordinates of V56 but are not packed into the whole-body model yet"])
    (out/"report57.json").write_text(json.dumps(rep, indent=1, default=float), encoding="utf-8")
    head = dict(sounds=web, controls=V.CONTROLS, rest=[V.REST[k] for k in V.CONTROLS], media={k: [float(x) for q in V.ORDER for x in (V.params(k, lip_adh=600.)[q] if q == "nozzle" else (V.params(k, lip_adh=600.)[q],))] for k in V.MEDIA}, checks=ok); t = Path(__file__).with_name("page.template.html").read_text(encoding="utf-8"); wasm = base64.b64encode(Path(__file__).with_name("voice.wasm").read_bytes()).decode()
    (out/"voice57.html").write_text(t.replace("/*HEAD*/null", json.dumps(head, separators=(",", ":")).replace("</", "<\\/")).replace("/*WASM*/", wasm), encoding="utf-8"); log(f"wrote {out}"); return rep
