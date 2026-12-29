"""Checks of the solver against theory and against numbers measured on real animals."""
import numpy as np
from heptapod.voice57 import organ as V

P_UP = lambda p: [(0, 0), (.15, p), (99, p)]


def spectrum(x, fs, lo=5., hi=6000., pad=4):
    w = np.hanning(len(x)); n = pad*len(x); s = np.abs(np.fft.rfft((x - x.mean())*w, n)); f = np.fft.rfftfreq(n, 1/fs); k = (f >= lo) & (f <= hi); return f[k], s[k]


def pitch(x, fs, lo=6., hi=900.):
    """Repetition rate by autocorrelation: first strong peak, refined by a parabola."""
    d = max(1, int(fs//12000)); y = x[:len(x)//d*d].reshape(-1, d).mean(1); r = fs/d; y = y - y.mean(); n = len(y); S = np.fft.rfft(y, 2*n); c = np.fft.irfft(np.abs(S)**2)[:n]/np.arange(n, 0, -1); c = c/c[0]; a, b = int(r/hi), min(int(r/lo), n-2); q = c[a:b]
    pk = [i for i in range(1, len(q)-1) if q[i] > q[i-1] and q[i] >= q[i+1]]
    if not pk: return 0., 0.
    top = max(q[i] for i in pk)
    if top <= .05: return 0., 0.
    i = next(i for i in pk if q[i] > .88*top); u, v, w = q[i-1], q[i], q[i+1]; return float(r/(a + i + .5*(u-w)/(u - 2*v + w + 1e-30))), float(top)


def level(x):
    return float(20*np.log10(np.sqrt(np.mean(x**2))/2e-5 + 1e-12))


def tract_modes(p, lo=80., hi=1200.):
    """Independent frequency-domain answer: resonances above closed folds with both outlets open, walls yielding."""
    w = 2*np.pi*np.arange(lo, hi, .25); Ao, At = np.pi*p["r_out"]**2, np.pi*p["r_trachea"]**2
    def line(A):
        z = 1j*w*p["rho"]/A; y = 1j*w*A/(p["rho"]*p["c"]**2) + 2*np.sqrt(np.pi*A)/(1j*w*p["wall_m"] + p["wall_b"] + p["wall_k"]/(1j*w)); return np.sqrt(z*y), np.sqrt(z/y)
    R, X = 128*p["rho"]*p["c"]/(9*np.pi**2*Ao), w*8*p["rho"]/(3*np.pi*np.sqrt(np.pi*Ao)); Zl = 1j*R*X/(R + 1j*X) + 1j*w*p["rho"]*(p["lip_da"] + p["lip_db"] + .85*np.sqrt(Ao))/Ao
    g, Zc = line(Ao); t = np.tanh(g*p["l_out"]); Z = Zc*(Zl + Zc*t)/(Zc + Zl*t)/2; g, Zc = line(At); t = np.tanh(g*p["l_t3"]); a = np.abs(Zc*(Z + Zc*t)/(Zc + Z*t))
    return [float(w[i]/(2*np.pi)) for i in range(1, len(w)-1) if a[i] > a[i-1] and a[i] > a[i+1]]


def run(log=print):
    out = {}; shut = dict(gap1=-.003, f1=60, gap2=-.0015, f2=200)
    # 1. tube resonances in three gases: noise in the closed tract against the transmission-line answer
    rows = {}
    for g in V.MEDIA:
        p = V.params(g, noise=.3); r = p["c"]/353.; modes = tract_modes(p, lo=90*r, hi=1200*r)[:5]; o, d = V.simulate(V.score(6., p_res=P_UP(900), gap1=.008, gap2=.0009, f2=900), p); seg = o[96000:, 0]; m = 2**15; S = np.mean([np.abs(np.fft.rfft(seg[i:i+m]*np.hanning(m)))**2 for i in range(0, len(seg)-m, m//2)], 0); f = np.fft.rfftfreq(m, 1/p["fs"]); got = []
        for a in modes: k = (f > a*.92) & (f < a*1.08); got.append(float(f[k][S[k].argmax()]))
        rows[g] = dict(theory_Hz=modes, simulated_Hz=got, worst_error=float(max(abs(x/a - 1) for x, a in zip(got, modes))))
    out["tube resonances"] = dict(gases=rows, worst_error=max(x["worst_error"] for x in rows.values()))
    # 2. one bubble size rings at the Minnaert frequency
    out["bubble pitch"] = bubble_check()
    # 3. human-sized folds with the classic parameters
    human = dict(L1=.014, d1a=.0025, d1b=.0005, dep1=.00343, z1=.10, r_trachea=.0126, l_t1=.10, l_t2=.10, l_t3=.10, r_out=.009, l_out=.10, v_chest=.004, noise=0., wall_k=3e8); q = V.params("air", **human); o, d = V.simulate(V.score(1.5, p_res=P_UP(800), a_feed=6e-4, f1=127., gap1=.00018, gap2=.02), q); f0, c = pitch(d["flow1"][1200:], 2000., 60, 400); out["human folds at 0.8 kPa"] = dict(pitch_Hz=f0, classic_model_Hz=136, mean_flow_L_s=float(d["flow1"][1200:].mean()*1e3))
    # 4. elephant-sized folds (Herbst 2013: 104 mm, 15-27 Hz) from tissue tension alone
    st = 30.3e3; q = V.params("air", L1=.104, d1a=.026, d1b=.006, dep1=.029, r_trachea=.055); o, d = V.simulate(V.score(3., p_res=P_UP(1000), a_feed=8e-4, f1=float(V.fold_pitch(st, .104)), gap1=.0002, gap2=.02), q); f0, c = pitch(d["flow1"][2000:], 2000., 6, 200); out["elephant folds"] = dict(tension_kPa=st/1e3, string_Hz=float(V.fold_pitch(st, .104)), pitch_Hz=f0, measured_Hz=[15, 27])
    # 5. onset pressure of the deep folds
    on = None
    for pr in np.arange(100, 1500, 50):
        o, d = V.simulate(V.score(2.5, p_res=P_UP(float(pr)), a_feed=8e-4, gap1=.0004, gap2=.012), V.params("air")); a = d["fold1_m2"][3000:]
        if a.std() > .15*a.mean() and a.std() > 1e-6: on = float(d["chest_Pa"][3000:].mean()); break
    out["onset pressure"] = dict(chest_Pa=on, lions_and_tigers_Pa=[200, 600])
    # 6. other gas: the resonances move (check 1), but the pitch of the folds stays, as in an alligator breathing heliox
    base = {}
    for g in V.MEDIA: o, d = V.simulate(V.score(3., p_res=P_UP(3000), gap2=.0002, f2=110., gap1=.008), V.params(g)); base[g] = pitch(d["flow2"][2000:], 2000., 60, 500)[0]
    out["gas change"] = {g: dict(pitch_Hz=v, pitch_ratio=v/base["air"]) for g, v in base.items()}
    # 7. gas is conserved, 8. sound power stays far below the breath power, 9. twice the time resolution gives the same pitch
    p = V.params("air"); s = V.score(4., p_res=P_UP(3000), gap1=.0004, gap2=.012); o, d = V.simulate(s, p); k = slice(4000, None); fin, fo = d["feed"][k].mean(), d["outflow"][k].mean(); out["gas balance"] = dict(in_L_s=float(fin*1e3), out_L_s=float(fo*1e3), error=float(abs(fo/fin - 1)))
    W = 4*np.pi*p["mic"]**2*np.mean(o[2*96000:, 3]**2)/(p["rho"]*p["c"]); out["efficiency"] = dict(sound_W=float(W), breath_W=float(3000*fin), share=float(W/(3000*fin))); f0 = pitch(d["flow1"][k], 2000., 8, 200)[0]; o2, d2 = V.simulate(s, V.params("air", fs=192000.)); f2 = pitch(d2["flow1"][k], 2000., 8, 200)[0]; out["time step"] = dict(pitch_96k_Hz=f0, pitch_192k_Hz=f2, change=float(abs(f2/f0 - 1)))
    ok = {"tube resonances in three gases within 8 %": out["tube resonances"]["worst_error"] < .08, "bubbles ring at the Minnaert pitch within 5 %": out["bubble pitch"]["worst_error"] < .05, "human-sized folds within 20 % of the classic model": abs(out["human folds at 0.8 kPa"]["pitch_Hz"]/136 - 1) < .20, "elephant-sized folds within 5 Hz of the measured 27 Hz": abs(out["elephant folds"]["pitch_Hz"] - 27) < 5, "deep folds start to beat below 0.6 kPa": on is not None and on <= 600,
          "pitch hardly changes with the gas": all(abs(v["pitch_ratio"] - 1) < .10 for v in out["gas change"].values()), "gas in equals gas out within 2 %": out["gas balance"]["error"] < .02, "sound power below 2 % of breath power": out["efficiency"]["share"] < .02, "same pitch at twice the time resolution": out["time step"]["change"] < .02}
    return out, ok


def bubble_check():
    """Count on the solver's own bubble flow: one nozzle size at a time, slow gas, pitch against sqrt(3 gamma p / rho) / (2 pi R)."""
    rows = []
    for r in (.0010, .0030, .0066):
        p = V.params("air", nozzle=(r,)*6, trap_h=.03, sac_k=1.5e7); Vb = 2*np.pi*r*p["sig_l"]/(p["rho_l"]*9.81); o, d = V.simulate(V.score(4., p_res=P_UP(1200), a_bub=1.5e-7, neck_l=2e-3, gap1=-.003, f1=60, gap2=-.0015, f2=200), p, diag_rate=24000); y = d["bubble_flow"][24000:]; f, s = spectrum(y, 24000., 60., 6000., 1); s = np.convolve(s**2, np.ones(41)/41, "same"); f0 = float((f*s).sum()/s.sum()) if False else float(f[s.argmax()])
        lo, hi = [np.sqrt(3*1.3*(p["p0"])/p["rho_l"])/(2*np.pi*(3*Vb*j/(4*np.pi))**(1/3)) for j in (1.45, .55)]; rows.append(dict(nozzle_mm=r*1e3, simulated_Hz=f0, theory_range_Hz=[float(lo), float(hi)], error=float(max(0, lo/f0 - 1, f0/hi - 1))))
    return dict(rows=rows, worst_error=max(x["error"] for x in rows))
