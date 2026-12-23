"""Original pressure-fed nonlinear source and geometry-derived resonator proxy.
Produces an illustrative independent sound stage, not a reconstruction.
"""
from pathlib import Path
import numpy as np, json, wave, math, time, resource
from physiology47 import geometry,load
def run(fs=16000,duration=9.0,write=False):
    if fs<8000 or fs>64000 or duration<=0:raise ValueError('sample rate/length')
    g=geometry(load());rr=[]
    for j in range(2):
        cavity=g[f'voice.resonator{j}']['lumen_m3'];neck=g[f'voice.neck{j}'];L=neck['length_m'];A=neck['lumen_m3']/L;r=math.sqrt(A/math.pi)
        rr.append(343/(2*math.pi)*math.sqrt(A/(cavity*(L+1.7*r))))
    d=json.loads(Path('physiology47_trace.json').read_text())['respiratory']
    t=np.arange(int(fs*duration))/fs
    tt=np.array([p['time_s'] for p in d]);flow=np.interp(t+5,tt,[p['voice_flow_L_s'] for p in d])
    # Actuator-controlled stiffness/tension changes original source frequencies.
    f1=43+19*(.5+.5*np.sin(t*2*np.pi*.19))+9*np.sin(t*2*np.pi*.41)
    f2=71+27*(.5+.5*np.sin(t*2*np.pi*.23+1.))
    # Normalize gas drive, never normalize silence into a signal.
    gdrive=np.clip(flow/2.5,0,1.2)
    x=.001;y=0.;u=.0007;v=0.;r1=0.;rv1=0.;r2=0.;rv2=0.;out=np.empty(len(t));src=np.empty(len(t));hit=0
    dt=1/fs;wR1=2*np.pi*rr[0];wR2=2*np.pi*rr[1];old=0.
    for i,drive in enumerate(gdrive):
        w1=2*np.pi*f1[i];w2=2*np.pi*f2[i]
        # velocities scaled by instantaneous frequency; nonlinear negative
        # damping above onset threshold, passive loss below it.
        mu=.36*(drive-.14);m2=.28*(drive-.19)
        y+=dt*w1*((mu-.22*x*x)*y-x+.055*u)
        x+=dt*w1*y
        v+=dt*w2*((m2-.22*u*u)*v-u+.035*x)
        u+=dt*w2*v
        # Soft impact impulse only when reed displacement exceeds assumed stop.
        contact=max(abs(x)-.85,0)*np.sign(x)
        if contact!=0:hit+=1
        raw=drive*(.65*x+.32*u+.18*x*u+.23*contact*contact*np.sign(x))
        src[i]=raw
        # Geometry-derived cavity modes, damped band-pass pressure proxies.
        rv1+=dt*wR1*(raw-r1-.32*rv1);r1+=dt*wR1*rv1
        rv2+=dt*wR2*(raw-r2-.46*rv2);r2+=dt*wR2*rv2
        diff=(raw-old)*fs/1000;old=raw
        out[i]=.45*raw+.28*rv1+.22*rv2+.05*diff
    if not np.all(np.isfinite(out)):raise ArithmeticError('unstable voice')
    peak=float(np.max(abs(out)));signal=out*min(.85/max(peak,1e-12),.95)
    spec=abs(np.fft.rfft(signal*np.hanning(len(signal))));freq=np.fft.rfftfreq(len(signal),1/fs)
    top=np.argsort(spec[1:])[-8:]+1;top=top[np.argsort(-spec[top])]
    # 10ms RMS envelope. Data for browser, not necessarily acoustic SPL.
    k=max(1,int(fs*.02));rms=[float(np.sqrt(np.mean(signal[i:i+k]**2))) for i in range(0,len(signal),k)]
    result=dict(sample_rate_Hz=fs,seconds=duration,geometry_resonators_Hz=rr,peak_unscaled=peak,output_peak=float(np.max(abs(signal))),output_RMS=float(np.sqrt(np.mean(signal**2))),top_spectral_peaks_Hz=freq[top].tolist(),impact_samples=hit,envelope_rms=rms,scope='Illustrative original nonlinear oscillator synthesis driven by computed airflow; no empirical radiated SPL or anatomical tissue calibration')
    if write:
        with wave.open('voice47.wav','wb') as f:f.setnchannels(1);f.setsampwidth(2);f.setframerate(fs);f.writeframes(np.rint(signal*32767).astype('<i2').tobytes())
    return result
if __name__=='__main__':
    a=run(write=True);b=run(32000)
    assert a['output_peak']<=1 and a['output_RMS']>0 and b['output_peak']<=1
    a['refinement_RMS_delta']=abs(a['output_RMS']-b['output_RMS']);a['refinement_main_peak_delta_Hz']=abs(a['top_spectral_peaks_Hz'][0]-b['top_spectral_peaks_Hz'][0])
    Path('voice47_report.json').write_text(json.dumps(a,indent=2));print({k:v for k,v in a.items() if k!='envelope_rms'})
