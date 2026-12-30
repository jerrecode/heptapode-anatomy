"""Unilateral local spring reactions for prescribed free wall separation."""
import json
from pathlib import Path
import numpy as np

def response(radius,eta,stiffness=.02,n=96):
    # Effective paired-wall stiffness in kPa/mm. Integrate one side of contact.
    if not (0<radius<100 and 0<=eta<=.401 and 0<stiffness<10 and n>=8):
        raise ValueError('invalid section')
    if eta<=.35:
        return [0.,0.,0.]
    x=(np.arange(n)+.5)/n
    z=x[:,None]*32
    t=np.clip((z-9)/23,0,1)
    w=1-t*t*(3-2*t)
    local=15.05+(radius-15.05)*w
    a=local*np.exp(eta*w)
    b=local*np.exp(-eta*w)
    # Match the axial taper of the 3D indentation.
    free=2*b*np.sqrt(1-x*x)*(1-(eta/.35)**3*w*np.exp(-3*x*x))
    pressure=stiffness*np.maximum(-free,0)
    gap=free+pressure/stiffness
    assert gap.min()>-1e-10 and pressure.min()>=0 and np.max(abs(gap*pressure))<1e-10
    area=4*a*32/n**2
    # 1 kPa mm² = 1 mN
    force=float(np.sum(pressure*area))
    peak=2*radius*np.exp(-eta)*stiffness*((eta/.35)**3-1)
    return [force,float(np.sum((pressure>0)*area)),float(peak)]

def build():
    s=Path('Genesis-V64-Closure.html').read_text()
    i=s.index('window.pinched64=')+len('window.pinched64=')
    series,n=json.JSONDecoder().raw_decode(s[i:])
    for rows,mean,control in series:
        for row in rows:
            row.extend(np.round(response(row[1],row[2]),7).tolist())
        peak=max(rows,key=lambda r:r[5])
        print('peak mN, area mm2, peak kPa',peak[5:])
        assert rows[0][5]==rows[-1][5]==0
        if peak[5]:
            fine=response(*peak[1:3],n=384)
            assert abs(peak[5]/fine[0]-1)<.001
            assert np.isclose(response(*peak[1:3],stiffness=.04)[0],2*peak[5])
    assert response(15,.35)==[0,0,0]
    try:response(-1,.37)
    except ValueError:pass
    else:raise AssertionError
    s=s[:i]+json.dumps(series,separators=(',',':'))+s[i+n:]
    def sub(a,b):
        nonlocal s
        assert s.count(a)==1,a
        s=s.replace(a,b)
    sub('id="measure"','id="reaction64" style="color:#82e2d4;line-height:1.55"></div><label>Effective stiffness <select id="spring64"><option value="0.5">0.01</option><option value="1" selected>0.02</option><option value="2">0.04</option></select> kPa/mm</label><p style="font-size:12px">Assumed paired-wall stiffness. Changes estimated force only. Shape and flow follow the original replay.</p><div id="measure"')
    sub('const [p,r,e,q,b]=trace[i]', 'const [p,r,e,q,b,F,A,P]=trace[i]')
    sub(" el('measure').textContent=", """ const gain=Number(el('spring64').value);
 el('reaction64').textContent='Force per wall '+(F*gain).toFixed(2)+' mN · Contact '+A.toFixed(1)+' mm² · Peak '+(1000*P*gain).toFixed(1)+' Pa';
 el('measure').textContent=""")
    sub("el('peak').onchange=update;", "el('spring64').onchange=paint;el('peak').onchange=update;")
    sub("+' · Oval control '+b.toFixed(2)+' mL/s'", "+' · '+window.pinched64[j][0][i][5].toFixed(2)+' mN per wall at 0.02 kPa/mm'")
    sub('id="pinch" style="','id="pinch" style="max-height:88vh;overflow:auto;')
    Path('Genesis-V64-Reaction.html').write_text(s)
if __name__=='__main__':
    build()
