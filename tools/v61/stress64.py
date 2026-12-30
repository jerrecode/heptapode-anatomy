"""Equivalent circular thick-wall pressure stresses, relative to outside pressure."""
import json
from pathlib import Path
import numpy as np
from fusion63 import paths

def stress(a,b,dp):
    if np.any(a<=0) or np.any(b<=a) or not np.isfinite([a,b,dp]).all():
        raise ValueError('invalid section')
    axial=dp*a*a/(b*b-a*a)
    return 2*axial+dp,2*axial,axial

def build(s=None):
    if s is None: s=Path('Genesis-V64-Wall.html').read_text()
    def read(key):
        return np.array(json.JSONDecoder().raw_decode(s.split(key,1)[1])[0])
    t=read('const series=')
    bands=read('const bands64=')
    outer,inner=paths[1][4,3:]
    k=t[:,:,3]/15.05-1
    v=k*(bands[2,1]+bands[2,0]*k)
    A,B=bands[0]
    a=inner*(1+k)
    b=outer*(1+2*v/(B+np.sqrt(B*B+4*A*v)))
    dp=t[:,:,2]-t[:,:,1]
    hi,ho,z=stress(a,b,dp)
    # Integrated hoop resultant equals net pressure load on a longitudinal cut.
    assert np.allclose(z*(b-a)+z*b*b*(1/a-1/b),dp*a)
    assert np.allclose(hi-2*z,dp) and np.allclose(ho,2*z)
    assert stress(1,2,0)==(0,0,0)
    assert np.allclose(stress(1,2,-3),[-5,-2,-1])
    try: stress(1,1,1)
    except ValueError: pass
    else: raise AssertionError
    for i in range(3):
        print(i,'inner hoop kPa',hi[i].min(),hi[i].max(),'negative frames',sum(dp[i]<0),'thickness mm',(b-a)[i].min(),(b-a)[i].max())
    series=np.stack([dp,b-a,hi,ho,z],axis=-1).round(6)
    ui="""<div style="font-size:13px;margin:6px 0">
    <strong>Inner hoop stress · kPa</strong> <span id="stressRange"></span>
    <svg viewBox="0 0 400 74" style="display:block;width:100%;background:#08191f">
    <path d="M0 37H400" stroke="#71878e"/><path id="stressCurve" fill="none" stroke="#70ddce" stroke-width="1.5"/>
    <path id="stressMarker" stroke="#ffb184"/></svg>
    <div id="stressInfo" style="line-height:1.55"></div>
    <small>Circular section · closed ends · relative to external pressure. Negative values indicate compression. Buckling is unresolved.</small></div>"""
    code="""const stressData=DATA;
let lastStress=-1;
function showStress(j,i){
 const rows=stressData[j], [dp,h,hi,ho,z]=rows[i];
 if(lastStress!==j){
  const limit=Math.ceil(Math.max(...rows.map(r=>Math.abs(r[2]))));
  $('stressRange').textContent='±'+limit;
  $('stressCurve').setAttribute('d',rows.map((r,n)=>(n?'L':'M')+(n*400/999)+' '+(37-36*r[2]/limit)).join(' '));
  lastStress=j
 }
 $('stressMarker').setAttribute('d','M'+(400*i/999)+' 0v74');
 $('stressInfo').textContent='Wall '+h.toFixed(2)+' mm · ΔP '+dp.toFixed(2)+' kPa · Hoop inside '+hi.toFixed(2)+' / outside '+ho.toFixed(2)+' kPa · Axial '+z.toFixed(2)+' kPa';
}
""".replace('DATA',json.dumps(series.tolist(),separators=(',',':')))
    s=s.replace('let radialTimer=null;','let radialTimer=null;'+code).replace('function radialDraw(){',"""function radialDraw(){
 showStress($('forceLoad').selectedIndex,+$('stepLoad').value);""")
    s=s.replace('<small>Radial vein 3',ui+'<small>Radial vein 3')
    s=s.replace('id="loadPanel" style="','id="loadPanel" style="max-height:46vh;overflow:auto;')
    assert s.count('id="stressInfo"')==1
    return s

if __name__=='__main__':
    Path('Genesis-V64-Stress.html').write_text(build())
